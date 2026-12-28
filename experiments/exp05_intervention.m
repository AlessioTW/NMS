%EXP05_INTERVENTION How much must transmission drop for the epidemic to die out? (SIRS)
%
%   The question of Fig. 3D of the paper, with known parameters and for every simulator:
%     1) SSA runs up to day 100 with the parameters of the paper. The runs that still have
%        infected people give the starting states, the same for all the methods
%     2) from day 100 beta is multiplied by alpha = 1, 0.95, ..., 0.70 and every method
%        goes on up to day 250: share of runs with nobody infected at the end
%   The process has no memory, a run can start again from any state
%   (test_restart_same_distribution checks it for JSF).
%   The ODE never reaches I = 0: for it we also report the share of runs with I < 1.
%   Saves results/exp05.mat and figures exp05.png and exp05_trajectories.png

setup_paths();

% settings
t_change = 100;            % day of the intervention
t_end = 250;               % last day
alphas = 1:-0.05:0.70;     % beta multipliers after t_change
nrun = 500;                % SSA runs of step 1
meths = sirs_methods({'SSA', 'RSSA', 'JSF', 'HRSSA euler', 'tau-leap', 'ODE'});

% 1) states at day 100, from SSA
model = model_sirs(1e5);
model.tspan = [0 t_change];
S = run_ensemble(@ssa_direct, model, struct('tout', [0 t_change], 'max_cpu', Inf), nrun, 1, ...
                 @(tr, in) struct('x', in.x_end));
X0 = [S.x];
X0 = X0(:, X0(2, :) > 0);  % only the epidemics that are still going on
n = size(X0, 2);
fprintf('%d of %d epidemics still going on at day %d (infected: median %d)\n', ...
        n, nrun, t_change, round(median(X0(2, :))));

% 2) from there with the lower beta
nm = numel(meths);
na = numel(alphas);
P = nan(nm, na);           % share of runs with I = 0 at t_end
P_ci = nan(nm, na);
P1 = nan(nm, na);          % share with I < 1
time = nan(1, nm);         % minutes, all the alphas
for j = 1:nm
    t0 = tic;
    for i = 1:na
        m = model;
        m.p.beta = alphas(i) * model.p.beta;
        % different seeds for each method and alpha
        I_end = continue_runs(meths(j).fun, m, meths(j).opts, X0, t_end - t_change, ...
                              1 + 1e5 * (j * na + i));
        P(j, i) = mean(I_end <= 0);   % <= because with tau-leaping I can be negative
        P1(j, i) = mean(I_end < 1);
        P_ci(j, i) = 1.96 * sqrt(P(j, i) * (1 - P(j, i)) / n);
    end
    time(j) = toc(t0) / 60;
    fprintf('%-12s %s  (%.1f min)\n', meths(j).label, sprintf('%6.2f', P(j, :)), time(j));
end
fprintf('%-12s %s\n', 'ODE, I < 1', sprintf('%6.2f', P1(end, :)));
fprintf('%-12s %s\n', 'alpha', sprintf('%6.2f', alphas));

% save the results
labels = {meths.label};
save('results/exp05.mat', 'P', 'P_ci', 'P1', 'time', 'alphas', 'labels', 'X0', ...
     't_change', 't_end', 'nrun');

% share of extinct epidemics against the reduction of beta
figure;
hold on
for j = 1:nm
    x = 100 * (1 - alphas) + 0.25 * (j - (nm + 1) / 2);   % small shift of the error bars
    errorbar(x, P(j, :), P_ci(j, :), '-o', 'LineWidth', 1.2, 'DisplayName', labels{j});
end
plot(100 * (1 - alphas), P1(end, :), 'k--', 'DisplayName', 'ODE, I < 1');
hold off
xlabel(sprintf('reduction of \\beta from day %d (%%)', t_change));
ylabel(sprintf('share of epidemics extinct by day %d', t_end));
ylim([-0.02 1.02]);
legend('Location', 'best');
grid on
exportgraphics(gcf, 'results/exp05.png');

% representative trajectories after the intervention (only SSA and JSF)
alpha_plot = 0.70;
ntraj_plot = min(30, n);
figure('Position', [100 100 1000 650]);
tiledlayout(1, 2, 'TileSpacing', 'compact');

for j = 1:2
    if j == 1
        simfun = @ssa_direct;
        label = 'SSA';
        popts = struct('max_cpu', Inf);
    else
        simfun = @jsf_simulate;
        label = 'JSF';
        popts = sirs_methods({'JSF'}).opts;
    end

    m = model;
    m.p.beta = alpha_plot * model.p.beta;
    trajs = continue_trajectories(simfun, m, popts, X0(:, 1:ntraj_plot), ...
                                  t_end - t_change, 2e5 + j * 1000);

    nexttile;
    plot_trajectories(trajs, m, popts);
    title(sprintf('%s, \\beta reduced by %d%%', label, round(100*(1-alpha_plot))));
end
exportgraphics(gcf, 'results/exp05_trajectories.png');

function I_end = continue_runs(simfun, model, opts, X0, days, seed0)
% one run of "days" days from each column of X0, infected at the end (1 x n)
n = size(X0, 2);
I_end = nan(1, n);
parfor k = 1:n
    m = model;
    m.x0 = X0(:, k);
    m.tspan = [0 days];    % (the rates do not depend on time) the clock restarts from 0
    o = opts;
    o.tout = [0 days];
    o.seed = seed0 + k;
    [~, info] = simfun(m, o);
    I_end(k) = info.x_end(2);
end
end

function trajs = continue_trajectories(simfun, model, opts, X0, days, seed0)
%CONTINUE_TRAJECTORIES Run representative continuations for plot_trajectories.
n = size(X0, 2);
trajs = repmat(struct('t', [], 'X', [], 'regime', []), 1, n);
parfor k = 1:n
    m = model;
    m.x0 = X0(:, k);
    m.tspan = [0 days];
    o = opts;
    o.tout = 0:2:days;
    o.seed = seed0 + k;
    [traj, ~] = simfun(m, o);
    trajs(k) = traj;
end
end
