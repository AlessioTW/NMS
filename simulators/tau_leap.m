function [traj, info] = tau_leap(model, opts)
%TAU_LEAP Tau-leaping with fixed step, as in the authors' code (TauLeapingMethod.m).
%
%   Input:
%   model   struct from make_model
%   opts    struct with
%             tau      (1 x 1) step (the paper uses 0.01 and 0.1 for the SIRS)
%             tout, seed, max_cpu as in ssa_direct
%   Output:
%   traj    struct with t (1 x K), X (n x K), regime []
%   info    struct with method, cpu, n_events, n_steps, n_switch, n_reject,
%           t_extinct (1 x n), x_end (n x 1), aborted
%
%   In each step every reaction fires Poisson(lambda*tau) times. Negative propensities
%   count as 0 and the state can go below 0, as in the authors' code.
arguments
    model (1,1) struct
    opts  (1,1) struct
end

cpu0 = tic;

% poissrnd uses the global random stream
rng(opts.seed, 'twister');

% local copies
eta = model.eta;
lambda = model.lambda;
p = model.p;
n = size(eta, 1);
tout = opts.tout;
tau = opts.tau;

% initial state and number of steps
rec = traj_init(tout, n, false);
t0 = model.tspan(1);
t = t0;
V = model.x0;
Nt = round((tout(end) - t0) / tau);   % we need an integer here
t_extinct = nan(1, n);
n_events = 0;
n_steps = 0;
aborted = false;

for i = 1:Nt
    % propensities, negative ones set to 0
    a = lambda(t, V, p);
    a(a < 0) = 0;

    % how many times each reaction fires in the step, all applied together
    K = poissrnd(a * tau);
    V_new = V + eta * K;   % (if tau is too large here we can go below 0)
    t_new = t0 + i * tau;

    % V stays the same during the whole step
    rec = traj_fill(rec, t, t_new, V);
    % first time each species reaches 0 or goes below it
    hit = (V_new <= 0) & (V > 0) & isnan(t_extinct');
    t_extinct(hit) = t_new;
    V = V_new;
    t = t_new;
    n_events = n_events + sum(K);
    n_steps = n_steps + 1;

    % time limit, checked every 100 steps
    if mod(n_steps, 100) == 0 && toc(cpu0) > opts.max_cpu
        aborted = true;
        break
    end
end

% the last state lasts until the end
if ~aborted
    rec = traj_fill(rec, t, Inf, V);
end

traj = rmfield(rec, 'k');
info = struct('method', 'tau', 'cpu', toc(cpu0), 'n_events', n_events, ...
              'n_steps', n_steps, 'n_switch', 0, 'n_reject', 0, ...
              't_extinct', t_extinct, 'x_end', V, 'aborted', aborted);
end
