function [traj, info] = hrssa_simulate(model, opts)
%HRSSA_SIMULATE HRSSA simulator algorithm.
%
%   Input:
%   model   struct from make_model
%   opts    struct from hrssa_default_opts
%
%   Output:
%   traj    struct with fields t (time, 1 x K), X (state, n x K), regime (tell if species are discrete or continuos, n x K logical)
%   info    struct with fields method, cpu, n_events, n_steps, n_switch,
%   n_reject, t_extinct, x_end, aborted
arguments
    model (1,1) struct
    opts  (1,1) struct = hrssa_default_opts(model)
end

t_start_cpu = tic;

% Initialize random stream for reproducibility
s = RandStream('mt19937ar', 'Seed', opts.seed);

% save frequent used fields into local variables
t       = model.tspan(1);
tf      = model.tspan(2);
x       = model.x0(:); % initial state
n       = numel(x);
eta     = model.eta;
m       = size(eta, 2);
all_idx = (1:m)';

tout    = opts.tout;
max_cpu = opts.max_cpu;
delta   = opts.delta;
do_round = opts.round;

rec       = traj_init(tout, n, true);
n_events  = 0; % number of total accepted stochastic jumps 
n_steps   = 0; % number of ODE integration (fast reactions)
n_switch  = 0; % number of changes in interval [lo, hi] 
n_reject  = 0; % number of RSSA candidate rejections
aborted   = false;

t_extinct = nan(1, n); % vector to save time in which a specie is extincted
t_extinct(x' == 0) = t; % initialize it with current time for species that are currently 0

% helper function to calculate interval, bounds and partition
    function [lo, hi, aLo, aHi, slow, fast, slow_idx, aHi_slow, is_disc] = update_regime(t_curr, x_curr)
        [lo, hi]     = fluctuation_interval(x_curr, delta);
        [aLo, aHi]   = propensity_bounds(model, t_curr, lo, hi, all_idx);
        [slow, fast] = hrssa_partition(model, lo, aLo, opts);
        slow_idx     = find(slow); %idx of slow reactions
        aHi_slow     = sum(aHi(slow)); %sum of high values of slow reaction propensities
        
        % A specie is discrete if not touched by any fast reaction
        if any(fast)
            is_disc = ~any(eta(:, fast) ~= 0, 2);
            % eta(:, fast) contains fast reactions stoichiometric matrix
            % eta(:, fast) ~= 0, true in (i,j) if fast reaction j consumes or
            % produces specie i
            % any(..., 2) works row by row, check if on a row exists at
            % least 1 true (specie i is modified by fast reaction j)
        else
            is_disc = true(n, 1);
        end

    end

[lo, hi, aLo, aHi, slow, fast, slow_idx, aHi_slow, is_disc] = update_regime(t, x);

while t < tf
    if toc(t_start_cpu) > max_cpu
        aborted = true;
        break;
    end

    % no slow reactions active, we need to manage only fast reactions
    if aHi_slow <= 0
        if ~any(fast)
            % no slow or fast reactions, fill trajectory and exit
            rec = traj_fill(rec, t, tf, x, is_disc);
            t = tf;
            break;
        end

        tau_rem = tf - t; %remaining time, we don't have slow reaction active so we can integrate till tf (or till we exit boxes)
        [x_new, t_stop, left] = hrssa_fast_integrate(model, x, t, tau_rem, lo, hi, fast, opts);
        rec = traj_fill(rec, t, t_stop, x, is_disc);
        n_steps = n_steps + 1;

        t = t_stop;
        x = x_new;
        t_extinct(isnan(t_extinct) & (x' <= 0)) = t;
        % save extinction time for species

        if left % we need to recalculate interval, bounds and partition
            n_switch = n_switch + 1;
            [lo, hi, aLo, aHi, slow, fast, slow_idx, aHi_slow, is_disc] = update_regime(t, x);
            if do_round
                x(is_disc) = stochastic_round(x(is_disc), s);
                t_extinct(isnan(t_extinct) & (x' <= 0)) = t;
            end
        else
            break;
        end
        continue;
    end

    % extract candidate time for next slow reaction
    tau = -log(rand(s)) / aHi_slow;

    % slow jump happen after tf, forget about it, same as last case (no
    % slow reactions)
    if t + tau > tf
        tau_rem = tf - t;
        [x_new, t_stop, left] = hrssa_fast_integrate(model, x, t, tau_rem, lo, hi, fast, opts);
        rec = traj_fill(rec, t, t_stop, x, is_disc);
        n_steps = n_steps + 1;

        t = t_stop;
        x = x_new;
        t_extinct(isnan(t_extinct) & (x' <= 0)) = t;

        if left
            n_switch = n_switch + 1;
            [lo, hi, aLo, aHi, slow, fast, slow_idx, aHi_slow, is_disc] = update_regime(t, x);
            if do_round
                x(is_disc) = stochastic_round(x(is_disc), s);
                t_extinct(isnan(t_extinct) & (x' <= 0)) = t;
            end
            continue;
        else
            break;
        end
    end

    % slow reaction event happen before tf, integrate till t + tau
    [x_new, t_stop, left] = hrssa_fast_integrate(model, x, t, tau, lo, hi, fast, opts);
    rec = traj_fill(rec, t, t_stop, x, is_disc);
    n_steps = n_steps + 1;

    t = t_stop;
    x = x_new;
    t_extinct(isnan(t_extinct) & (x' <= 0)) = t;

    % we exited the boxes at t_stop, < t + tau, slow event time was calculated with
    % values that now are not valid, we don't need to manage the slow event
    if left
        n_switch = n_switch + 1;
        [lo, hi, aLo, aHi, slow, fast, slow_idx, aHi_slow, is_disc] = update_regime(t, x);
        if do_round
            x(is_disc) = stochastic_round(x(is_disc), s);
            t_extinct(isnan(t_extinct) & (x' <= 0)) = t;
        end
        continue;
    end

    % we integrated till t_tau, we are still in boxes. we can run rssa to
    % accept/reject slow event

    [k, acc] = rssa_select(model, t, x, aLo, aHi, slow_idx, s);
    n_reject = n_reject + ~acc; % update count of rejections

    if acc
        x = x + eta(:, k);
        if do_round
            x(is_disc) = max(0, x(is_disc));
        end
        n_events = n_events + 1;
        t_extinct(isnan(t_extinct) & (x' <= 0)) = t;

        % if with the jump we are outside boxes, we need to recalculate interval, bounds and partition
        if any(x < lo | x > hi)
            n_switch = n_switch + 1;
            [lo, hi, aLo, aHi, slow, fast, slow_idx, aHi_slow, is_disc] = update_regime(t, x);
            if do_round
                x(is_disc) = stochastic_round(x(is_disc), s);
                t_extinct(isnan(t_extinct) & (x' <= 0)) = t;
            end
        end
    end
end


% trajectory fill till last point of tout time grid
rec = traj_fill(rec, t, tout(end) + 1e-12, x, is_disc);
traj = rec;
info = struct( ...
    'method',    'hrssa', ...
    'cpu',       toc(t_start_cpu), ...
    'n_events',  n_events, ...
    'n_steps',   n_steps, ...
    'n_switch',  n_switch, ...
    'n_reject',  n_reject, ...
    't_extinct', t_extinct, ...
    'x_end',     x, ...
    'aborted',   aborted);
end