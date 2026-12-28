function model = model_sirs(N0, p)
%MODEL_SIRS SIRS with demography, 9 reactions as in the authors' code.
%
%   Input:
%   N0      (1 x 1) population size (default 1e5)
%   p       struct with beta, gamma, omega, kappa, mu (default: the values of the paper)
%
%   Output:
%   model   struct from make_model, species S, I, R, C
%
%   r1  S + I -> 2I   beta*S*I/N   infection (also adds 1 to the counter C)
%   r2  I -> R        gamma*I      recovery
%   r3  R -> S        omega*R      waning immunity
%   r4  S -> 2S       kappa*S      births (newborns are susceptible)
%   r5  I -> I + S    kappa*I
%   r6  R -> R + S    kappa*R
%   r7  S -> 0        mu*S         deaths
%   r8  I -> 0        mu*I
%   r9  R -> 0        mu*R
%   N = S + I + R. Time in days, tspan = 4 years.
%   C only counts the infections, no propensity depends on it.
arguments
    N0 (1,1) double = 1e5
    p  (1,1) struct = default_params()
end

% stoichiometry, rows S I R C, columns r1..r9
eta_minus = [1 0 0 1 0 0 1 0 0;
             1 1 0 0 1 0 0 1 0;
             0 0 1 0 0 1 0 0 1;
             0 0 0 0 0 0 0 0 0];
% births keep the parent and add one S
eta_plus  = [0 0 1 2 1 1 0 0 0;
             2 0 0 0 1 0 0 0 0;
             0 1 0 0 0 1 0 0 0;
             1 0 0 0 0 0 0 0 0];

% initial state: 2 infected, nobody recovered
x0 = [N0 - 2; 2; 0; 0];

model = make_model('sirs', {'S', 'I', 'R', 'C'}, eta_minus, eta_plus, ...
                   @(t, V, p) sirs_rates(V, p), @(t, V, p) sirs_jacobian(V, p), ...
                   p, x0, [0 4*365]);
end


function p = default_params()
% parameters of the paper (per day)
p.beta  = 2/7;          % infection, R0 = beta/gamma = 2
p.gamma = 1/7;          % recovery after one week on average
p.omega = 1/365;        % immunity lasts one year on average
p.kappa = 1/(85*365);   % birth rate, life expectancy of 85 years
p.mu    = 1/(85*365);   % death rate, same as births to keep the population stable
end


function a = sirs_rates(V, p)
S = V(1);  I = V(2);  R = V(3);
N = S + I + R;   % living people, without the counter C

a = [p.beta * S * I / N;   % r1 infection
     p.gamma * I;          % r2 recovery
     p.omega * R;          % r3 waning immunity
     p.kappa * S;          % r4-r6 births
     p.kappa * I;
     p.kappa * R;
     p.mu * S;             % r7-r9 deaths
     p.mu * I;
     p.mu * R];
end


function J = sirs_jacobian(V, p)
% J(k, i) = derivative of rate k with respect to species i
% (JSF needs it to know how the rates change while S, I and R flow)
S = V(1);  I = V(2);  R = V(3);
N = S + I + R;
J = zeros(9, 4);

% infection: beta*S*I/N depends on R through N
J(1, 1) =  p.beta * I * (I + R) / N^2;
J(1, 2) =  p.beta * S * (S + R) / N^2;
J(1, 3) = -p.beta * S * I / N^2;

% linear reactions
J(2, 2) = p.gamma;
J(3, 3) = p.omega;
J(4, 1) = p.kappa;
J(5, 2) = p.kappa;
J(6, 3) = p.kappa;
J(7, 1) = p.mu;
J(8, 2) = p.mu;
J(9, 3) = p.mu;
end
