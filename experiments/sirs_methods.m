function M = sirs_methods(names)
%SIRS_METHODS Simulators to compare on the SIRS, each one with its settings.
%
%   Input:
%   names   (1 x q) cell of char, any of 'SSA', 'RSSA', 'JSF', 'HRSSA', 'HRSSA euler',
%           'tau-leap', 'ODE'
%
%   Output:
%   M       (1 x q) struct array with
%             label   name for tables and figures
%             fun     function handle @(model, opts) -> [traj, info]
%             opts    settings of the method (tout and seed are set by the experiments)
%
%   JSF          Omega = 1e3 (0 for the counter C) and dt = 0.01 (as in the paper
%   HRSSA        hrssa_default_opts (fast reactions solved with ode45)
%   HRSSA euler  the same with the euler solver and dt = 0.01, as JSF
%   tau-leap     tau = 0.01, as in the paper
arguments
    names (1,:) cell
end

hopts = hrssa_default_opts(model_sirs(1e5));
heuler = hopts;
heuler.ode = 'euler';
heuler.dt = 0.01;

M = repmat(struct('label', '', 'fun', [], 'opts', struct()), 1, numel(names));
for j = 1:numel(names)
    M(j).label = names{j};
    switch names{j}
        case 'SSA'
            M(j).fun = @ssa_direct;
        case 'RSSA'
            M(j).fun = @rssa_simulate;
            M(j).opts = hopts;
        case 'JSF'
            M(j).fun = @jsf_simulate;
            M(j).opts =  struct('Omega', [1e3; 1e3; 1e3; 0], 'dt', 0.01);   % Omega of S, I, R and C
        case 'HRSSA'
            M(j).fun = @hrssa_simulate;
            M(j).opts = hopts;
        case 'HRSSA euler'
            M(j).fun = @hrssa_simulate;
            M(j).opts = heuler;
        case 'tau-leap'
            M(j).fun = @tau_leap;
            M(j).opts = struct('tau', 0.01);
        case 'ODE'
            M(j).fun = @ode_reference;
    end
    M(j).opts.max_cpu= Inf;   % no time limit
end
end
