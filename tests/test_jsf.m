function tests = test_jsf
%TEST_JSF Tests of JSF (simulate_JSF). A species is discrete when V <= Omega.
%
%   first_jump, clock   the time of the first jump of a discrete species must follow
%                       P(no jump by t) = exp(-Lambda(t)), Lambda = integral of the
%                       propensity c*A(t) with A(t) = A0 + k0*t (eq. 17 of the paper)
%   switch              type 1 discrete -> continuous, after a jump above Omega
%                       type 2 continuous -> discrete, when the flow reaches Omega
%                       type 3 continuous -> discrete, after a jump below Omega
%   high/low omega      very high: same as ssa_direct, low: Euler solution of the ODE
%   restart             stop and start again from the same state, as exp05 does
%   Run with runtests('tests/test_jsf.m')
tests = functiontests(localfunctions);
end


function setupOnce(testCase)
setup_paths();
end


function test_first_jump_constant_rate(testCase)
% k0 = 0: A is constant and B is born at rate c*A0 = 2
c = 0.002;  A0 = 1000;  k0 = 0;
E = first_jump_lambda(c, A0, k0, 10, 1000);
check_exponential(testCase, E);
end


function test_first_jump_growing_rate(testCase)
% A grows by 200 per unit time, the rate of B grows linearly (b > 0 in eq. 17)
c = 0.002;  A0 = 1000;  k0 = 200;
E = first_jump_lambda(c, A0, k0, 5, 1000);
check_exponential(testCase, E);
end


function test_first_jump_falling_rate(testCase)
% A falls by 150 per unit time (still above Omega = 10 at t = 5), b < 0 in eq. 17
c = 0.004;  A0 = 1000;  k0 = -150;
E = first_jump_lambda(c, A0, k0, 5, 1000);
check_exponential(testCase, E);
end


function test_clock_restarts_after_jump(testCase)
% constant rate 2 up to T = 3: the number of births of B is Poisson with mean 6
c = 0.002;  A0 = 1000;  T = 3;  nrun = 2000;
model = clock_model(c, A0, 0);
o = struct('tout', [0 T], 'Omega', [10; 1e9], 'dt', 0.01, 'max_cpu', Inf);
B = zeros(1, nrun);
for k = 1:nrun
    o.seed = k;
    tr = jsf_simulate(model, o);
    B(k) = tr.X(2, end);
end
mu = c * A0 * T;
% mean within 4 standard errors and variance equal to the mean (Poisson)
testCase.verifyLessThan(abs(mean(B) - mu), 4 * sqrt(mu / nrun));
testCase.verifyEqual(var(B) / mean(B), 1, 'AbsTol', 0.15);
end


function test_stochastic_round_mean(testCase)
% 3.7 becomes 4 with probability 0.7 and 3 otherwise,  the mean stays 3.7
s = RandStream('mt19937ar', 'Seed', 1);
n = 20000;
v = zeros(1, n);
for i = 1:n
    v(i) = stochastic_round(3.7, s);
end
testCase.verifyTrue(all(v == 3 | v == 4));
testCase.verifyEqual(mean(v), 3.7, 'AbsTol', 0.02); % sd of the mean is about 0.003
end


function test_stochastic_round_integer(testCase)
% integers do not change
s = RandStream('mt19937ar', 'Seed', 2);
testCase.verifyEqual(stochastic_round([5; 0; 12], s), [5; 0; 12]);
end


function test_switch_type2_one_run(testCase)
% X -> 0 at rate X, from 1000 with Omega = 100: X flows down like 1000*exp(-t) and
% becomes discrete at 100 after about log(10) = 2.30 days
[model, o] = death_model();
o.seed = 1;
[~, ~, h] = jsf_simulate(model, o);
X = h.V(1, :);
j = find(X <= 100, 1); % step of the switch
testCase.verifyEqual(X(j), 100); % the switch puts X exactly on Omega
testCase.verifyEqual(h.t(j), log(10), 'AbsTol', 0.02); % Euler with dt = 0.01 is a bit early
% before: continuous and close to the exact solution
testCase.verifyTrue(all(X(1:j-1) > 100));
k = find(h.t <= 1, 1, 'last');
testCase.verifyEqual(X(k), 1000 * exp(-h.t(k)), 'RelTol', 0.01);
% after: integers that never go up (only deaths)
after = X(j:end);
testCase.verifyTrue(all(after == round(after)));
testCase.verifyTrue(all(diff(after) <= 0));
end


function test_switch_type2_extinction_time(testCase)
% after the switch the 100 individuals die one by one: the mean extinction time is
% the switch time plus 1 + 1/2 + ... + 1/100
[model, o] = death_model();
nrun = 400;
t_ext = nan(1, nrun);
for k = 1:nrun
    o.seed = k;
    [~, info] = jsf_simulate(model, o);
    t_ext(k) = info.t_extinct(1);
end
t_switch = log(10) / (-log(1 - o.dt) / o.dt); % switch time of the Euler flow
expected = t_switch + sum(1 ./ (1:100));
testCase.verifyLessThan(abs(mean(t_ext) - expected), 4 * std(t_ext) / sqrt(nrun));
end


function test_switch_type1(testCase)
% X -> 2X at rate X from 1 with Omega = 50: X jumps while X <= 50, then flows.
% For the pure birth process the mean at T is exp(T) and JSF keeps it, Euler with dt = 0.01 loses about 2%
nrun = 1000;
T = 5;
model = make_model('birth_test', {'X'}, 1, 2, @(t, V, p) V(1), @(t, V, p) 1, ...
                   struct(), 1, [0 T]);
o = struct('tout', [0 T], 'Omega', 50, 'dt', 0.01, 'max_cpu', Inf);
XT = zeros(1, nrun);
ok = true(1, nrun);
for k = 1:nrun
    o.seed = k;
    [tr, ~, h] = jsf_simulate(model, o);
    XT(k) = tr.X(end);
    X = h.V(1, :);
    low = X(X <= 50);
    ok(k) = all(low == round(low)); % up to Omega only integers
end
testCase.verifyTrue(all(ok));
testCase.verifyTrue(any(XT ~= round(XT))); % above Omega it flows
se = std(XT) / sqrt(nrun);
testCase.verifyLessThan(abs(mean(XT) - exp(T)), 4 * se + 0.03 * exp(T));
end


function test_switch_type3(testCase)
% A + B -> B at rate 0.05*A*B: A = 100.4 is continuous (Omega = 100) and does not
% move until the jump takes it to 99.4 <= Omega. Then it becomes discrete, rounded
% to 100 with probability 0.4 and to 99 with probability 0.6 (mean kept)
nrun = 2000;
lambda  = @(t, V, p) 0.05 * V(1) * V(2);
dlambda = @(t, V, p) [0.05 * V(2), 0.05 * V(1)];
model = make_model('type3_test', {'A', 'B'}, [1; 1], [0; 1], lambda, dlambda, ...
                   struct(), [100.4; 1], [0 3]);
o = struct('tout', [0 3], 'Omega', [100; 1e9], 'dt', 0.01, 'max_cpu', Inf);
after = zeros(1, nrun);
for k = 1:nrun
    o.seed = k;
    [~, ~, h] = jsf_simulate(model, o);
    after(k) = h.V(1, find(h.V(1, :) < 100.4, 1)); % first step after the jump
end
testCase.verifyTrue(all(after == 99 | after == 100));
testCase.verifyEqual(mean(after == 100), 0.4, 'AbsTol', 0.05);
end


function test_high_omega_matches_ssa(testCase)
% Omega above any reachable value= every species is discrete
model = model_simple('error');
n = 2000;
o = struct('tout', [0 1], 'max_cpu', Inf, 'dt', 0.01, 'Omega', 1e9);
X_jsf = zeros(1, n);
X_ssa = zeros(1, n);
for k = 1:n
    o.seed = k;
    tr = jsf_simulate(model, o);
    X_jsf(k) = tr.X(end);
    o.seed = n + k;          % different seeds for the two samples
    tr = ssa_direct(model, o);
    X_ssa(k) = tr.X(end);
end

% same distribution (two-sample KS) and same mean within 4 standard errors
[~, p] = kstest2(X_jsf, X_ssa);
testCase.verifyGreaterThan(p, 1e-3);
se = sqrt(var(X_jsf)/n + var(X_ssa)/n);
testCase.verifyLessThan(abs(mean(X_jsf) - mean(X_ssa)), 4*se);
end


function test_low_omega_follows_ode(testCase)
% X starts at 10 and grows, with Omega = 5 it is always continuous. The model is linear:
% at the end X is near X0*exp((alpha - beta)*t)
model = model_simple('error');
o = struct('tout', [0 1], 'max_cpu', Inf, 'dt', 0.001, 'Omega', 5, 'seed', 1);
tr = jsf_simulate(model, o);
exact = model.x0 * exp(model.p.alpha - model.p.beta);
testCase.verifyEqual(tr.X(end), exact, 'RelTol', 1e-3);
end


function test_restart_same_distribution(testCase)
% X at t = 5 from one run (0 -> 5) and from five runs of one day each, every one from the
% last state of the run before. Birth-death 'death' from 100 with Omega = 10: X flows
% at the start and jumps at the end (it reaches 10 at t = 4.6)
model = model_simple('death');
n = 1000;
o = struct('Omega', 10, 'dt', 0.01, 'max_cpu', Inf);
X_one =  zeros(1, n);
X_steps = zeros(1, n);
for k = 1:n
    % one run from 0 to 5
    o.tout = [0 5];
    o.seed = k;
    tr = jsf_simulate(model, o);
    X_one(k) = tr.X(end);
    % five runs of one day, each with its own seed
    m = model;
    for d = 1:5
        o.tout = [d - 1, d];
        o.seed = 10000 + 5 * k + d;
        [~, info] = jsf_simulate(m, o);
        m.x0 = info.x_end;
    end
    X_steps(k) = m.x0;
end
[~, p] = kstest2(X_one, X_steps);
testCase.verifyGreaterThan(p, 1e-3);
se = sqrt(var(X_one) / n + var(X_steps) / n);
testCase.verifyLessThan(abs(mean(X_one) - mean(X_steps)), 4 * se);
end


function model = clock_model(c, A0, k0)
% two species: A flowing (A0 = 1000 > Omega = 10), B discrete (Omega = 1e9)
% r1 changes A at the constant speed k0 (0 -> A if k0 >= 0, A -> 0 if k0 < 0)
% r2 A -> A + B with propensity c*A, always a jump (B is discrete)
if k0 >= 0
    eta_minus = [0 1; 0 0];
    eta_plus  = [1 1; 0 1];
else
    eta_minus = [1 1; 0 0];
    eta_plus  = [0 1; 0 1];
end
p = struct('c', c, 'k', abs(k0));
lambda  = @(t, V, p) [p.k; p.c * V(1)];
dlambda = @(t, V, p) [0, 0; p.c, 0];
model = make_model('clock_test', {'A', 'B'}, eta_minus, eta_plus, lambda, dlambda, ...
                   p, [A0; 0], [0 1]);
end


function E = first_jump_lambda(c, A0, k0, T, nrun)
% Lambda at the first jump of B, one value per run (exponential with mean 1 if correct)
model = clock_model(c, A0, k0);
o = struct('tout', [0 T], 'Omega', [10; 1e9], 'dt', 0.01, 'max_cpu', Inf);
E = zeros(1, nrun);
for k = 1:nrun
    o.seed = k;
    [~, ~, h] = jsf_simulate(model, o);
    tau = h.t(find(h.V(2, :) >= 1, 1)); % exact time of the first jump
    E(k) = c * (A0 * tau + k0 * tau^2 / 2);
end
end


function check_exponential(testCase, E)
% KS test against an exponential with mean 1
% (a very small p means that the clocks are wrong)
[~, p] = kstest(E, 'CDF', makedist('Exponential', 'mu', 1));
testCase.verifyGreaterThan(p, 1e-3);
end


function [model, o] = death_model()
% X -> 0 at rate X, from X0 = 1000, Omega = 100, up to T = 20
model = make_model('death_test', {'X'}, 1, 0, @(t, V, p) V(1), @(t, V, p) 1, ...
                   struct(), 1000, [0 20]);
o = struct('tout', [0 20], 'Omega', 100, 'dt', 0.01, 'max_cpu', Inf);
end
