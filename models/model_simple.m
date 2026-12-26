function model = model_simple(name)
%MODEL_SIMPLE Small models of the paper: birth-death, Lotka-Volterra and multiscale.
%
%   Input:
%   name    'birth'           birth-death, births dominate, X0 = 1 up to T = 20 (SI 2)
%           'death'           birth-death, deaths dominate, X0 = 100 up to T = 30 (SI 2)
%           'error'           birth-death, short run from X0 = 10 up to T = 1 (SI 1C)
%           'lotka_volterra'  prey X and predators Y (Fig. 1)
%           'multiscale'      autocatalysis with two time scales (SI 3)
%
%   Output:
%   model   struct from make_model
arguments
    name (1,:) char
end

switch name
    case 'birth'
        model = birth_death(name, 1, 0.5, 1, 20);
    case 'death'
        model = birth_death(name, 0.5, 1, 100, 30);
    case 'error'
        model = birth_death(name, 1, 0.5, 10, 1);
    case 'lotka_volterra'
        model = lotka_volterra(name);
    case 'multiscale'
        model = multiscale(name);
end
end


function model = birth_death(name, alpha, beta, x0, T)
% r1  X -> 2X   alpha*X
% r2  X -> 0    beta*X
% Exact mean: E[X(t)] = X0*exp((alpha - beta)*t), useful for the tests
p = struct('alpha', alpha, 'beta', beta);

eta_minus = [1 1];
eta_plus  = [2 0];

lambda  = @(t, V, p) [p.alpha * V(1); p.beta * V(1)];
% (linear model: here the jacobian is constant)
dlambda = @(t, V, p) [p.alpha; p.beta];

model = make_model(name, {'X'}, eta_minus, eta_plus, lambda, dlambda, p, x0, [0 T]);
end


function model = lotka_volterra(name)
% r1  X -> 2X       alpha*X     prey birth
% r2  Y -> 0        gamma*Y     predator death
% r3  X + Y -> 2Y   beta*X*Y    predation
% Values from the authors' code (SimpleJSF.m): 5 prey, 10 predators, T = 100
p = struct('alpha', 1.5, 'beta', 0.2, 'gamma', 2);
x0 = [5; 10];

% rows X Y, columns r1..r3
eta_minus = [1 0 1;
             0 1 1];
eta_plus  = [2 0 0;
             0 0 2];

lambda  = @(t, V, p) [p.alpha * V(1);
                      p.gamma * V(2);
                      p.beta  * V(1) * V(2)];
dlambda = @(t, V, p) [p.alpha,        0;
                      0,              p.gamma;
                      p.beta * V(2),  p.beta * V(1)];

model = make_model(name, {'X', 'Y'}, eta_minus, eta_plus, lambda, dlambda, p, x0, [0 100]);
end


function model = multiscale(name)
% r1  X + Y -> 2X + Y   alpha*X*Y   (Y is a catalyst)
% r2  X -> 2X           beta*X
% r3  X -> 0            gamma*X
% r4  Y -> 0            delta*Y     (Y disappears fast)
% X0 = 10, Y0 = 100 as in SI 3. The SI gives no final time: 0.275 is from the authors'notebook (their notebook uses Y0 = 1000)
p = struct('alpha', 1, 'beta', 10, 'gamma', 50, 'delta', 100);
x0 = [10; 100];

% rows X Y, columns r1..r4, in r1 Y comes back unchanged
eta_minus = [1 1 1 0;
             1 0 0 1];
eta_plus  = [2 2 0 0;
             1 0 0 0];

lambda  = @(t, V, p) [p.alpha * V(1) * V(2);
                      p.beta  * V(1);
                      p.gamma * V(1);
                      p.delta * V(2)];
dlambda = @(t, V, p) [p.alpha * V(2), p.alpha * V(1);
                      p.beta,         0;
                      p.gamma,        0;
                      0,              p.delta];

model = make_model(name, {'X', 'Y'}, eta_minus, eta_plus, lambda, dlambda, p, x0, [0 0.275]);
end
