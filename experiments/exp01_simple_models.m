%EXP01_SIMPLE_MODELS All the simulators on the small models of the paper (Fig. 1, SI 2, SI 3).
%
%   Every run gives one number:
%     birth           time to reach X = 50 (missing if the population dies out)
%     death           time of extinction
%     lotka_volterra  time of extinction of the predators (missing if they survive)
%     multiscale      time of extinction of X
%   For each model and method: share of the runs with that number, its mean, KS test
%   against SSA and mean CPU time, 5000 runs. JSF with Omega = 10, 100 and 1000.
%   For the death process the exact distribution is known and it is drawn in the figure.
%   Saves results/exp01.mat and results/exp01.png

setup_paths();

% settings
nrun = 5000;
models = {'birth', 'death', 'lotka_volterra', 'multiscale'};
T = [15, 30, 6, 0.275];              % last time
step = [0.01, 0.01, 0.01, 1e-4];     % step of tau-leaping, JSF and HRSSA
names = {'time to reach X = 50', 'time of extinction', 'extinction of the predators', ...
         'time of extinction of X'};

% label, simulator, Omega (only for JSF), colour and line
meths = {
    'SSA',              @ssa_direct,     0,     [0 0 0],          '-'
    'RSSA',             @rssa_simulate,  0,     [0.5 0.5 0.5],    '--'
    'tau-leap',         @tau_leap,       0,     [0.85 0.45 0.10], '-'
    'JSF \Omega=10',    @jsf_simulate,   10,    [0.10 0.35 0.75], ':'
    'JSF \Omega=100',   @jsf_simulate,   100,   [0.10 0.35 0.75], '--'
    'JSF \Omega=1000',  @jsf_simulate,   1000,  [0.10 0.35 0.75], '-'
    'HRSSA',            @hrssa_simulate, 0,     [0.15 0.60 0.30], '-'
    };

nm = size(meths, 1);
nk = numel(models);
v = nan(nrun, nm, nk);      % the number of each run
share = nan(nm, nk);        % share of the runs that have it
ks_D = nan(nm, nk);         % KS test against SSA
ks_p = nan(nm, nk);
cpu = nan(nm, nk);          % mean time of a run (s)
for k = 1:nk
    model = model_simple(models{k});
    model.tspan = [0 T(k)];
    fprintf('\n%s: %s\n', models{k}, names{k});
    for j = 1:nm
        % the simulators read only the options they need
        o = hrssa_default_opts(model);
        o.ode = 'euler';
        o.dt = step(k);
        o.tau = step(k);
        o.Omega = meths{j, 3};
        % (every method has its own seeds: 1e5 + 1, 2e5 + 1 and so on)
        switch models{k}
            case {'birth', 'death'}
                S = run_ensemble(meths{j, 2}, model, o, nrun, 1 + 1e5 * j, ...
                                 @summary_stats_bd);
                if strcmp(models{k}, 'birth')
                    v(:, j, k) = [S.time_to_50];
                else
                    v(:, j, k) = [S.time_extinct];
                end
            case 'lotka_volterra'
                S = run_ensemble(meths{j, 2}, model, o, nrun, 1 + 1e5 * j, ...
                                 @(tr, in) struct('v', in.t_extinct(2), 'cpu', in.cpu));
                v(:, j, k) = [S.v];
            case 'multiscale'
                S = run_ensemble(meths{j, 2}, model, o, nrun, 1 + 1e5 * j, ...
                                 @(tr, in) struct('v', in.t_extinct(1), 'cpu', in.cpu));
                v(:, j, k) = [S.v];
        end
        x = v(~isnan(v(:, j, k)), j, k);
        share(j, k) = numel(x) / nrun;   % in x we have only the runs with a number
        cpu(j, k) = mean([S.cpu]);
        if j == 1
            x_ssa = x;
        else
            r = compare_distributions(x_ssa, x);
            ks_D(j, k) = r.ks_D;
            ks_p(j, k) = r.ks_p;
        end
        fprintf('%-16s share %.3f   mean %8.3f   KS D %.3f p %.3f   %.4f s\n', ...
                meths{j, 1}, share(j, k), mean(x), ks_D(j, k), ks_p(j, k), cpu(j, k));
    end
end

% death process: probability of being extinct at time t with X0 independent individuals
model = model_simple('death');
t = linspace(0, 25, 500);
e = exp((model.p.alpha - model.p.beta) * t);
exact = (model.p.beta * (1 - e) ./ (model.p.beta - model.p.alpha * e)).^model.x0;
[~, p_exact] = kstest(v(:, 1, 2), 'CDF', [t', exact']);
fprintf('\ndeath, SSA against the exact distribution: KS p %.3f\n', p_exact);

% save results
labels = meths(:, 1);
save('results/exp01.mat', 'models', 'names', 'labels', 'v', 'share', 'ks_D', 'ks_p', 'cpu', ...
     'p_exact', 'nrun', 'T', 'step');

% empirical distribution functions, one panel per model
figure('Position', [50 50 1200 750]);
tiledlayout(2, 2, 'TileSpacing', 'compact');
for k = 1:nk
    nexttile;
    hold on
    for j = 1:nm
        x = v(~isnan(v(:, j, k)), j, k);
        stairs(sort(x), (1:numel(x)) / numel(x), meths{j, 5}, 'Color', meths{j, 4}, ...
               'LineWidth', 1.3, 'DisplayName', labels{j});
    end
    if strcmp(models{k}, 'death')
        plot(t, exact, 'r:', 'LineWidth', 1.8, 'DisplayName', 'exact');
        lg = legend('Orientation', 'horizontal');
        lg.Layout.Tile = 'south';
    end
    hold off
    xlabel(names{k});
    ylabel('share of the runs');
    title(strrep(models{k}, '_', '-'), 'FontWeight', 'normal');
    grid on
end
exportgraphics(gcf, 'results/exp01.png');
