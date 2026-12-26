function tests = test_simulators
%TEST_SIMULATORS Tests of the models, SSA, tau-leaping, ODE, RSSA and HRSSA.
%
%   Birth-death 'error' has exact mean and variance at T = 1:
%     mean      X0*exp((alpha - beta)*T)
%     variance  X0*(alpha + beta)/(alpha - beta)*exp((alpha - beta)*T)*(exp((alpha - beta)*T) - 1)
%   RSSA is exact and must have the same distribution as SSA. HRSSA is the same as RSSA
%   when no reaction is fast, and the ODE when all the reactions are fast.
%   Run with runtests('tests/test_simulators.m')
tests = functiontests(localfunctions);
end


function setupOnce(testCase)
setup_paths();
end


function test_jacobians(testCase)
% dlambda of every model against central differences, at a random state
s = RandStream('mt19937ar', 'Seed', 1);
models = {model_simple('birth'), model_simple('lotka_volterra'), model_simple('multiscale'), ...
          model_sirs(1e3)};
for k = 1:numel(models)
    m = models{k};
    n = numel(m.x0);
    V = 10 + 100 * rand(s, n, 1);
    J = zeros(size(m.eta, 2), n);
    h = 1e-4;
    for i = 1:n
        d = zeros(n, 1);
        d(i) = h;
        % (we move species i up and down by h)
        J(:, i) = (m.lambda(0, V + d, m.p) - m.lambda(0, V - d, m.p)) / (2 * h);
    end
    testCase.verifyEqual(m.dlambda(0, V, m.p), J, 'AbsTol', 1e-5);
end
end


function test_ssa_mean_and_variance(testCase)
[m, mu, v] = exact_birth_death();
n = 5000;
x = last_x(@ssa_direct, m, struct(), n, 1);
testCase.verifyLessThan(abs(mean(x) - mu), 4 * sqrt(v / n));
testCase.verifyEqual(var(x) / v, 1, 'AbsTol', 0.1);
end


function test_tau_leap_mean(testCase)
% for a linear model the mean of tau-leaping is the Euler solution with step tau
m = model_simple('error');
n = 5000;
x = last_x(@tau_leap, m, struct('tau', 0.1), n, 1);
mu = m.x0 * (1 + 0.1 * (m.p.alpha - m.p.beta))^10;
testCase.verifyLessThan(abs(mean(x) - mu), 4 * std(x) / sqrt(n));
end


function test_ode(testCase)
[m, mu] = exact_birth_death();
[~, info] = ode_reference(m, struct('tout', [0 1]));
testCase.verifyEqual(info.x_end, mu, 'RelTol', 1e-2);
end


function test_rssa_matches_ssa(testCase)
for name = {'error', 'multiscale'}
    m = model_simple(name{1});
    x = last_x(@rssa_simulate, m, hrssa_default_opts(m), 3000, 1);
    y = last_x(@ssa_direct, m, struct(), 3000, 10001);
    [~, p] = kstest2(x, y);
    testCase.verifyGreaterThan(p, 1e-3);
end
end


function test_hrssa_all_slow_matches_ssa(testCase)
% gamma = Inf: no species is large enough for a fast reaction
for name = {'error', 'multiscale'}
    m = model_simple(name{1});
    o = hrssa_default_opts(m);
    o.gamma = Inf;
    x = last_x(@hrssa_simulate, m, o, 3000, 1);
    y = last_x(@ssa_direct, m, struct(), 3000, 10001);
    [~, p] = kstest2(x, y);
    testCase.verifyGreaterThan(p, 1e-3);
end
end


function test_hrssa_all_fast_follows_ode(testCase)
% theta = gamma = 0: every reaction is fast with both solvers
[m, mu] = exact_birth_death();
for solver = {'euler', 'ode45'}
    o = hrssa_default_opts(m);
    o.tout =[0 1];
    o.theta = 0;
    o.gamma = 0;
    o.dt = 1e-3;
    o.ode = solver{1};
    [~, info] = hrssa_simulate(m, o);
    testCase.verifyEqual(info.x_end, mu, 'RelTol', 1e-2);
end
end


function test_same_seed_same_run(testCase)
m = model_simple('death');
o = hrssa_default_opts(m);
o.tau = 0.01;
o.Omega = 10;
for f = {@ssa_direct, @tau_leap, @jsf_simulate, @rssa_simulate, @hrssa_simulate}
    a = f{1}(m, o);
    b = f{1}(m, o);
    testCase.verifyEqual(a.X, b.X);
end
end


function [m, mu, v] = exact_birth_death()
% mean and variance at T = 1
m = model_simple('error');
r = m.p.alpha - m.p.beta;
mu = m.x0 * exp(r);
v = m.x0 * (m.p.alpha + m.p.beta) / r * exp(r) * (exp(r) - 1);
end


function x = last_x(simfun, m, o, nrun, seed0)
% species X at the end of nrun runs
o.tout = m.tspan;
o.max_cpu = Inf;
S = run_ensemble(simfun, m, o, nrun, seed0, @(tr, in) struct('x', in.x_end(1)));
x = [S.x];
end
