function opts = JSF_default_opts(tspan)
    % Solver configuration (uses model.tspan if provided, otherwise defaults to [0, 20])
    if nargin < 1 || isempty(tspan)
        t0 = 0.0;
        tf = 20.0;
    else
        t0 = double(tspan(1));
        tf = double(tspan(2));
    end
    num_steps = 500;

    opts.seed    = 42;                 % Set to [] for non-deterministic runs
    opts.max_cpu = 60.0;               % Max wall-clock runtime in seconds
    opts.dt      = 0.01;               % Max internal solver step size
    opts.Omega   = 1000;                 % Switching threshold (scalar or n x 1 vector)
    opts.tout    = linspace(t0, tf, num_steps + 1).';
end

% JSF_default_opts