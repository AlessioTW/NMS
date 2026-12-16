function dx = hrssa_fast_rhs(t, x, model, fast)
%HRSSA_FAST_RHS Right-hand side of the ODEs for fast reactions only.
%
%   Input:
%   t       (1 x 1) current time
%   x       (n x 1) current state
%   model   struct from make_model
%   fast    (m x 1) boolean vector indicating fast reactions
%
%   Output:
%   dx      (n x 1) fast reactions quantities time derivative
arguments
    t     (1,1) double
    x     (:,1) double
    model (1,1) struct
    fast  (:,1) logical
end

if ~any(fast)
    dx = zeros(size(x));
    return;
end

% ignoring slow reaction, we calculate the derivative of x state 
% wrt time using propensities and eta matrix

lam = model.lambda(t, x, model.p); % propensities vector of current state x at current time t
dx  = model.eta(:, fast) * lam(fast); 
% product between eta (stoichiometric matrix) & propensity

end