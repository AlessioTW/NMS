function [traj, info] = ode_reference(model, opts)
%ODE_REFERENCE Deterministic model dV/dt = eta*lambda(t, V) solved with ode15s.
%
%   Input:
%   model   struct from make_model
%   opts    struct with tout (1 x K) recording grid
%
%   Output:
%   traj    struct with t (1 x K), X (n x K), regime []
%   info    struct with method, cpu, n_events (0), n_steps (solver steps), n_switch (0),
%           n_reject (0), t_extinct (1 x n, all NaN), x_end, aborted (false)
%
%   It shows the atto-foxes: populations that go below 1 and never die out.
arguments
    model (1,1) struct
    opts  (1,1) struct
end

cpu0 = tic;

% local copies
eta = model.eta;
lambda = model.lambda;
p = model.p;
n = size(eta, 1);
tout = opts.tout;

% solve (ode15s is for stiff problems, like the multiscale model)
rhs = @(t, V) eta * lambda(t, V, p);
sol = ode15s(rhs, [model.tspan(1) tout(end)], model.x0);

% solution on the grid
X = deval(sol, tout);   % deval gives the solution at the times we want

traj = struct('t', tout, 'X', X, 'regime', []);
info = struct('method', 'ode', 'cpu', toc(cpu0), 'n_events', 0, ...
              'n_steps', sol.stats.nsteps, 'n_switch', 0, 'n_reject', 0, ...
              't_extinct', nan(1, n), 'x_end', X(:, end), 'aborted', false);
end
