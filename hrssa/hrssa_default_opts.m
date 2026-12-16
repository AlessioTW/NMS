function opts = hrssa_default_opts(model)
%HRSSA_DEFAULT_OPTS Pre defined options for RSSA & HRSSA
%   model   struct from make_model function
%   opts    struct with common options & HRSSA specific parameters
arguments
    model (1, 1) struct
end

% Common options for all simulators
opts.tout = linspace(model.tspan(1), model.tspan(2), 1001); 
% TODO: aggiungere parametro con numero di intervalli per cui dividere
% (1001 non deve essere hardcoddato)

% creates a vector of 1001 equidistant points between t0 and tf
% list of time instant in which we want to see
% state to then do pictures of simulations
opts.seed = 1;  % fix a seed, could be any point, for multiple simulations obviously it has to be different
opts.max_cpu = Inf;

% RSSA parameters
opts.delta = 0.1; % between 0.1 and 0.2, for the fluctuation of states

% HRSSA parameters
opts.tau_fast = 1e-2;
opts.theta = 10;
opts.gamma = 100;

opts.ode = 'ode45'; 

% now precision tolerance for ode45
opts.RelTol = 1e-3;
opts.AbsTol      = 1e-6;
opts.InitialStep = 1e-2;

opts.dt          = 0.01; % fixed step length used only if .ode is 'euler'
opts.round       = true; % avoid bug of negative values
end