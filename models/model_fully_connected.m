function model = model_fully_connected(n, x0, k)
%MODEL_FULLY_CONNECTED Build a fully connected network with n species.
%   Every generic specie S_i transform itself into S_j (i ~= j) with rate k * x_i,
%   for a total m = n * (n - 1) reactions (380 reactions for n = 20).
%
%   Input:
%   n       (1 x 1) number of species (integer >= 2, default 20)
%   x0      (1 x 1) or (n x 1) initial state (default 20)
%   k       (1 x 1) transition constant of kinetics (default 1)
%
%   Output:
%   model   struct from make_model
arguments
    n  (1,1) double {mustBeInteger, mustBeGreaterThanOrEqual(n, 2)} = 20
    x0 (:,1) double {mustBeNonnegative} = 20
    k  (1,1) double {mustBeNonnegative} = 1
end

% Expands x0 as vector column (n x 1) if its scalar
if isscalar(x0)
    x0_vec = repmat(x0, n, 1);
elseif numel(x0) == n
    x0_vec = x0;
end

% Species names
species = reshape(cellstr(compose('S%d', 1:n)), 1, []);

% Build n * (n - 1) reactions, S_i -> S_j (with i ~= j)
m = n * (n - 1);
eta_minus = zeros(n, m);
eta_plus  = zeros(n, m);
src = zeros(m, 1); % reaction specie index for every reaction

r = 0;
for i = 1:n
    for j = 1:n
        if i ~= j
            r = r + 1;
            eta_minus(i, r) = 1;
            eta_plus(j, r)  = 1;
            src(r) = i;
        end
    end
end

% Jacobian matrix & parameters
% d(lambda_r)/d(x_l) = k if l == src(r), 0 otherwise
p = struct();
p.k   = k; % save constant in model parameters
p.src = src; % save src vector, reaction specie indexes
p.J   = full(sparse(1:m, src, k, m, n)); % build Jacobian matrix

% Propensity functions (m x 1) and analytical jacobian function (m x n)
lambda_fun  = @(t, V, p) p.k .* V(p.src); % constant wrt t, function to calculate propensities
dlambda_fun = @(t, V, p) p.J;

tspan = [0, 1];

model = make_model( ...
    'fully_connected', ...
    species, ...
    eta_minus, eta_plus, ...
    lambda_fun, dlambda_fun, ...
    p, x0_vec, tspan ...
);
end