function [traj, info, hist] = jsf_simulate(model, opts)
%JSF_SIMULATE Runs simulate_JSF with the same input and output as the other simulators.
%
%   Input:
%   model   struct from make_model
%   opts    struct with
%             tout     (1 x K) recording times
%             seed     (1 x 1) seed of the random numbers
%             Omega    (1 x 1) or (n x 1) switching threshold, discrete when V <= Omega
%             dt       (1 x 1) largest flow step
%             max_cpu  (1 x 1) seconds before the run is stopped
%
%   Output:
%   traj    struct with t (1 x K), X (n x K, state on tout) and regime (n x K logical,
%           true when the species is discrete)
%   info    struct with method, cpu, n_events, n_steps, n_switch, n_reject,
%           t_extinct (1 x n, first time each species drops to 0, NaN if never),
%           x_end (n x 1, state at the end), aborted
%   hist    struct with t (1 x S) and V (n x S), every internal step of simulate_JSF
%           (used by the tests to read the exact jump times)
arguments
    model (1,1) struct
    opts  (1,1) struct
end

n = numel(model.x0);

% same seed = same run, also inside parfor
rng(opts.seed, 'twister');

cpu0 = tic;
[t_hist, V_hist, V_tout] = simulate_JSF_opts(model, opts);
cpu = toc(cpu0);

% trajectory on the recording grid, on the rows we have species
traj.t = opts.tout;
traj.X = V_tout.';
traj.regime = traj.X <= opts.Omega(:);   % 1 = discrete, 0 = continuous

% first time each species goes from > 0 to 0
t_extinct = nan(1, n);
for i = 1:n
    j = find(V_hist(2:end, i) <= 0 & V_hist(1:end-1, i) > 0, 1);
    if ~isempty(j)
        t_extinct(i) = t_hist(j + 1);
    end
end

% simulate_JSF does not count events and switches (NaN)
info = struct('method', 'jsf', 'cpu', cpu, 'n_events', NaN, ...
              'n_steps', numel(t_hist) - 1, 'n_switch', NaN, 'n_reject', 0, ...
              't_extinct', t_extinct, 'x_end', V_hist(end, :).', ...
              'aborted', t_hist(end) < opts.tout(end));

hist = struct('t', t_hist.', 'V', V_hist.');
end
