function model = make_model(name, species, eta_minus, eta_plus, lambda, dlambda, p, x0, tspan)
%MAKE_MODEL Builds the model struct used by every simulator.
%
%   Input:
%   name        char, e.g. 'sirs'
%   species     (1 x n) cell of species names
%   eta_minus   (n x m) what each reaction consumes
%   eta_plus    (n x m) what each reaction produces
%   lambda      function handle @(t, V, p) -> (m x 1), all propensities in one call
%   dlambda     function handle @(t, V, p) -> (m x n), jacobian d(lambda)/dV
%   p           struct of parameters
%   x0          (n x 1) initial state
%   tspan       (1 x 2) [t0 tf]
%
%   Output:
%   model       struct with the inputs plus eta (n x m, eta_plus - eta_minus) and
%               depends (m x n logical, true if reaction k depends on species i)
%
%   Rows are species and columns are reactions, as eta in the paper.
arguments
    name      (1,:) char
    species   (1,:) cell
    eta_minus (:,:) double
    eta_plus  (:,:) double
    lambda    (1,1) function_handle
    dlambda   (1,1) function_handle
    p         (1,1) struct
    x0        (:,1) double
    tspan     (1,2) double
end

model.name = name;
model.species = species;
model.eta_minus = eta_minus;
model.eta_plus = eta_plus;
model.eta = eta_plus - eta_minus;   % net change of each species when a reaction fires
model.lambda = lambda;
model.dlambda = dlambda;
model.p = p;
model.x0 = x0;
model.tspan = tspan;

% which species each propensity depends on (HRSSA and RSSA use it for the bounds)
model.depends = find_depends(lambda, p, x0, tspan(1));
end


function dep = find_depends(lambda, p, x0, t0)
% change one species at a time in a few random states and see which propensities change
s = RandStream('mt19937ar', 'Seed', 0);
n = numel(x0);
m = numel(lambda(t0, x0, p));
dep = false(m, n);
scale = max(abs(x0), 10);   % states of the same size as x0
for trial = 1:5
    V = scale .* (0.5 + rand(s, n, 1));
    a = lambda(t0, V, p);
    for i = 1:n
        W = V;
        W(i) = 1.1 * W(i) + 1;   % only species i changes
        % (the rates that are different depend on species i)
        dep(:, i) = dep(:, i) | (lambda(t0, W, p) ~= a);
    end
end
end
