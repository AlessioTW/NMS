%EXP04_THRESHOLDS Error and time of JSF and HRSSA when their thresholds change (SIRS).
%
%   JSF     a species is discrete if V <= Omega: Omega = 10 ... 1e4 with dt = 0.01, then
%           dt = 0.1 and 0.5 with Omega = 1e3
%   HRSSA   a reaction is fast (ODE) if its propensity is above theta/tau_fast and its
%           species are above gamma: theta = 1, 10, 100 and gamma = 10, 100, 1000 with the
%           euler solver, then the defaults with ode45
%   Reference: the SSA runs of results/ssa_sirs_1e5_5000.mat (paper set, N0 = 1e5).
%   Measures for each setting, 1000 runs:
%     classes  largest difference of a share early/fade-out/endemic from SSA
%     peak     KS distance on the peak, runs with an epidemic
%     sd       standard deviation of the peak
%   The dashed line is the noise level: two samples of the same method have a larger error
%   only 5% of the times.
%   Saves results/exp04.mat and results/exp04.png

setup_paths();

% settings
nrun = 1000;
model = model_sirs(1e5);
tout = 0:4*365;

% list of the settings: method, label, simulator, options
T = {};
jsf = sirs_methods({'JSF'});
for Om = [10 30 100 300 1e3 3e3 1e4]
    o = jsf.opts;
    o.Omega = [Om; Om; Om; 0];
    T(end + 1, :) = {'JSF', sprintf('\\Omega %g', Om), jsf.fun, o};
end
for dt = [0.1 0.5]
    o = jsf.opts;
    o.dt = dt;
    T(end + 1, :) = {'JSF', sprintf('dt %g', dt), jsf.fun, o};
end
heu = sirs_methods({'HRSSA euler'});
for theta = [1 10 100]
    o = heu.opts;
    o.theta = theta;
    T(end + 1, :) = {'HRSSA', sprintf('\\theta %g', theta), heu.fun, o};
end
for gam = [10 1000] % gamma = 100 is the default, already done above
    o = heu.opts;
    o.gamma = gam;
    T(end + 1, :) = {'HRSSA', sprintf('\\gamma %g', gam), heu.fun, o};
end
hdef = sirs_methods({'HRSSA'});
T(end + 1, :) = {'HRSSA', 'ode45', hdef.fun, hdef.opts};
nt = size(T, 1);

% SSA reference
load('results/ssa_sirs_1e5_5000.mat', 'S');
S_ssa = S;
P_ssa = class_shares(S_ssa);
peak_ssa = [S_ssa(~strcmp({S_ssa.outcome}, 'early')).peak_value];

% runs of each setting
P = nan(nt, 3);
err_class = nan(1, nt);
err_peak = nan(1, nt);
sd_peak = nan(1, nt);
cpu = nan(1, nt);          % mean time of a run (s)
for j = 1:nt
    o = T{j, 4};
    o.tout = tout;
    % different seeds for each setting
    S = run_ensemble(T{j, 3}, model, o, nrun, 1 + 1e5 * j, @summary_stats_sirs);
    P(j, :) = class_shares(S);
    err_class(j) = max(abs(P(j, :) - P_ssa));
    peak = [S(~strcmp({S.outcome}, 'early')).peak_value];
    r = compare_distributions(peak_ssa, peak);
    err_peak(j) = r.ks_D;
    sd_peak(j) = std(peak);
    cpu(j) = mean([S.cpu]);
    fprintf('%-6s %-14s early %5.1f%%  fadeout %5.1f%%  endemic %5.1f%%   error: classes %.3f  peak %.3f   sd of the peak %.0f   %.2f s\n', ...
            T{j, 1}, T{j, 2}, 100 * P(j, :), err_class(j), err_peak(j), sd_peak(j), cpu(j));
end
% SSA timed in the same conditions as the others
S = run_ensemble(@ssa_direct, model, struct('tout', tout, 'max_cpu', Inf), 200, ...
                 1 + 1e5 * (nt + 1), @summary_stats_sirs);
cpu_ssa = mean([S.cpu]);
fprintf('SSA: sd of the peak %.0f, %.2f s\n', std(peak_ssa), cpu_ssa);

% noise level of the classes: error between two samples drawn from the shares of SSA
s = RandStream('mt19937ar', 'Seed', 1);
n1 = numel(S_ssa);
edges = [0, cumsum(P_ssa(1:2)), 1];
e0 = zeros(1, 2000);
for b = 1:numel(e0)
    a1 = histcounts(rand(s, 1, n1), edges) / n1;
    a2 = histcounts(rand(s, 1, nrun), edges) / nrun;
    e0(b) = max(abs(a1 - a2));   % same error we use for the settings
end
noise_class = quantile(e0, 0.95);
% noise level of the peak: 5% critical value of the KS test
n2 = nrun * (1 - P_ssa(1));                          % runs with an epidemic
noise_peak = 1.358 * sqrt(1 / numel(peak_ssa) + 1 / n2);   % 1.358 = constant of the KS test at 5%
fprintf('noise level (95%%): classes %.3f, peak %.3f\n', noise_class, noise_peak);

% save the results
settings = T(:, 1:2);
save('results/exp04.mat', 'settings', 'P', 'P_ssa', 'err_class', 'err_peak', 'sd_peak', ...
     'peak_ssa', 'cpu', 'cpu_ssa', 'noise_class', 'noise_peak', 'nrun');

% figure with one row per setting, one panel per measure
is_jsf = strcmp(T(:, 1), 'JSF')';
col = [0.10 0.35 0.75; 0.15 0.60 0.30];      % JSF blue, HRSSA green, as in exp06
vals = {err_class, err_peak, sd_peak, cpu};
refs = [noise_class, noise_peak, std(peak_ssa), cpu_ssa];
names = {'largest error on the shares', 'KS distance on the peak', 'sd of the peak', ...
         'mean time per run (s)'};
what = {'dashed: noise level', 'dashed: noise level', 'dashed: SSA', 'dashed: SSA'};
figure('Position', [50 50 1500 560]);
tiledlayout(1, 4, 'TileSpacing', 'compact');
for k = 1:4
    nexttile;
    plot(vals{k}(is_jsf), find(is_jsf), 'o', 'Color', col(1, :), 'MarkerFaceColor', col(1, :));
    hold on
    plot(vals{k}(~is_jsf), find(~is_jsf), 's', 'Color', col(2, :), 'MarkerFaceColor', col(2, :));
    xline(refs(k), 'k--', 'LineWidth', 1.2);
    hold off
    set(gca, 'YDir', 'reverse');             % first setting on top
    ylim([0.5 nt + 0.5]);
    yticks(1:nt);
    if k == 1
        yticklabels(strcat(T(:, 1), {' '}, T(:, 2)));
    else
        yticklabels([]);
    end
    if k == 4
        set(gca, 'XScale', 'log');
        xlim([1 50]);
    else
        xlim([0 1.08 * max([vals{k}, refs(k)])]);
    end
    xlabel(names{k});
    title(what{k}, 'FontWeight', 'normal');
    grid on
end
exportgraphics(gcf, 'results/exp04.png');
