function [traj, info] = ssa_direct(model, opts)
%SSA_DIRECT Gillespie direct method (the exact reference used in the paper).
%
%   Input:
%   model   struct from make_model
%   opts    struct with
%             tout     (1 x K) recording grid, the run stops at tout(end)
%             seed     (1 x 1) seed of the random stream
%             max_cpu  (1 x 1) seconds, after that the run stops with info.aborted = true
%
%   Output:
%   traj    struct with t (1 x K), X (n x K), regime []
%   info    struct with method, cpu, n_events, n_steps, n_switch, n_reject,
%           t_extinct (1 x n, first time each species drops to 0, NaN if never),
%           x_end (n x 1), aborted
arguments
    model (1,1) struct
    opts  (1,1) struct
end

cpu0 = tic;

% random stream of this run
s = RandStream('mt19937ar', 'Seed', opts.seed);

% local copies
eta = model.eta;
lambda = model.lambda;
p = model.p;
n = size(eta, 1);
tout = opts.tout;
tf = tout(end);

% initial state
rec = traj_init(tout, n, false);
t = model.tspan(1);
V = model.x0;
t_next = tout(1);   % next grid time to write
t_extinct = nan(1, n);
n_events = 0;
aborted = false;

while true
    % propensities
    a = lambda(t, V, p);
    a0 = sum(a);

    % absorbing state (nothing can happen anymore)
    if a0 <= 0
        break
    end

    % time of the next reaction (exponential with rate a0)
    tau = -log(rand(s)) / a0;
    % (the next reaction would be after the end)
    if t + tau > tf
        break
    end

    % record the state before the jump, if the jump passes a grid time
    if t + tau > t_next
        rec = traj_fill(rec, t, t + tau, V);
        t_next = tout(rec.k);
    end

    % which reaction fires: reaction k is chosen with probability a(k)/a0
    k = find(cumsum(a) > rand(s) * a0, 1);

    % update state and time
    V_old = V;
    V = V + eta(:, k);
    t = t + tau;
    n_events = n_events + 1;

    % first time each species hits 0
    hit = (V == 0) & (V_old > 0) & isnan(t_extinct');
    t_extinct(hit) = t;

    % time limit  checked every 1000 events
    if mod(n_events, 1000) == 0 && toc(cpu0) > opts.max_cpu
        aborted = true;
        break
    end
end

% the last state lasts until the end
if ~aborted
    rec = traj_fill(rec, t, Inf, V);
end

traj = rmfield(rec, 'k');
info = struct('method', 'ssa', 'cpu', toc(cpu0), 'n_events', n_events, ...
              'n_steps', 0, 'n_switch', 0, 'n_reject', 0, ...
              't_extinct', t_extinct, 'x_end', V, 'aborted', aborted);
end
