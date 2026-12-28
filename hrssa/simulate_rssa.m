function [traj, info] = rssa_simulate(model, opts)
%RSSA_SIMULATE Exact stochastic simulation using RSSA algorithm.
%
%   Input:
%   model   struct from make_model (uses x0, tspan, eta, lambda, depends, p)
%   opts    struct from hrssa_default_opts (uses tout, seed, max_cpu, delta)
%
%   Output:
%   traj    struct with fields t (time, 1 x K), X (state, n x K), regime (not used here, [])
%   info    struct with fields method, cpu, n_events, n_steps, n_switch,
%           n_reject, t_extinct, x_end, aborted
arguments
    model (1,1) struct
    opts  (1,1) struct = hrssa_default_opts(model)
end

t_start_cpu = tic;

% use local variables for access frequently used values
eta   = model.eta;
x     = model.x0;
t     = model.tspan(1);
tf    = model.tspan(2);
delta = opts.delta;

n = numel(x);
m = size(eta, 2);
idx = (1:m)';

% Initialize random stream for reproducibility
s = RandStream('mt19937ar', 'Seed', opts.seed);

% Initialize trajectory grid (has_regime = false -> traj.regime = [])
rec = traj_init(opts.tout, n, false);

% Initialize counters and extinction tracker
n_events  = 0;
n_switch  = 0; % counts fluctuation box updates in RSSA
n_reject  = 0;
aborted   = false;
t_extinct = NaN(1, n);
t_extinct(x == 0) = t;

% Initial fluctuation interval and propensity bounds
[lo, hi]   = fluctuation_interval(x, delta);
[aLo, aHi] = propensity_bounds(model, t, lo, hi, idx);
aHi0       = sum(aHi);

% Main RSSA loop
while t < tf % till final time
    % Check CPU timeout
    if toc(t_start_cpu) > opts.max_cpu
        aborted = true;
        break;
    end

    % no reaction can occur anymore
    if aHi0 <= 0
        rec = traj_fill(rec, t, tf, x, []); % fill from t to tf the current state x
        t = tf;
        break;
    end

    % Sample waiting time using upper bound sum aHi0
    tau = -log(rand(s)) / aHi0;
    t_next = t + tau;

    % If next event exceeds final time tf, fill grid up to tf and stop, no
    % event will occur before tf
    if t_next >= tf
        rec = traj_fill(rec, t, tf, x, []);
        t = tf;
        break;
    end

    % otherwise, advance time and fill trajectory grid before applying any state jump
    % before the jump, state is always the same: x
    rec = traj_fill(rec, t, t_next, x, []);
    t = t_next; % update time

    % Select candidate reaction and run RSSA acceptance test
    [k, acc] = rssa_select(model, t, x, aLo, aHi, idx, s);
    n_reject = n_reject + ~acc; % update count of rejections

    if acc
        % Apply stoichiometric update
        x = x + eta(:, k); % apply reaction k
        n_events = n_events + 1;

        % Check if any species reached 0
        newly_extinct = (x == 0) & isnan(t_extinct');
        if any(newly_extinct)
            t_extinct(newly_extinct) = t;
        end 
        % for statistical analysis and experiments comparison
        % and for saving exact time in which a specie extinct

        % Update fluctuation box and bounds ONLY if state left interval [lo, hi]
        if any(x < lo | x > hi)
            [lo, hi]   = fluctuation_interval(x, delta);
            [aLo, aHi] = propensity_bounds(model, t, lo, hi, idx);
            aHi0       = sum(aHi);
            n_switch   = n_switch + 1;
        end
    end
end

% Ensure final grid point at opts.tout(end) == tf is filled if not aborted
if ~aborted && t >= tf
    rec = traj_fill(rec, tf, tf, x, []);
    % save last element in the grid
end

traj.t      = rec.t;
traj.X      = rec.X;
traj.regime = [];

info.method    = 'rssa';
info.cpu       = toc(t_start_cpu);
info.n_events  = n_events;
info.n_steps   = 0; % count continuous flow steps
info.n_switch  = n_switch;
info.n_reject  = n_reject;
info.t_extinct = t_extinct;
info.x_end     = x;
info.aborted   = aborted;
end