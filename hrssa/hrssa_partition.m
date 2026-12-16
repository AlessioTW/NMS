function [slow, fast] = hrssa_partition(model, x, a, opts)
%HRSSA_PARTITION Partitions reactions into slow (stochastic) and fast (ODE).
%
%   Input:
%   model   struct from make_model
%   x       (n x 1) state vector (evaluated at lower bound lo)
%   a       (m x 1) propensity vector (evaluated at lower bound aLo)
%   opts    struct from hrssa_default_opts
%
%   Output:
%   slow    (m x 1) logical vector, true for slow reactions
%   fast    (m x 1) logical vector, true for fast reactions (~slow)
arguments
    model (1,1) struct
    x     (:,1) double {mustBeNonnegative}
    a     (:,1) double {mustBeNonnegative}
    opts  (1,1) struct
end

% saving in local variables
eta      = model.eta;
m        = size(eta, 2);
tau_fast = opts.tau_fast;
theta    = opts.theta;
gamma    = opts.gamma;

fast = false(m, 1);

for j = 1:m
    % first criteria: in fast reactions, product between propensity 
    % and tau must be higher than theta
    if a(j) * tau_fast < theta
        continue;
    end

    % second criteria: every species consumed or produced (eta(i,j) ~= 0)
    % must have more than gamma * |eta(i,j)| molecules
    involved = (eta(:, j) ~= 0);
    if ~any(involved)
        continue;
    end

    if all(x(involved) > gamma * abs(eta(involved, j)))
        fast(j) = true;
    end
end

slow = ~fast;
end