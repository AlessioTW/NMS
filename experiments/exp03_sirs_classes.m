%EXP03_SIRS_CLASSES JSF and HRSSA against SSA on many SIRS parameter sets (from Table SI 3).
%
%   Every run is an early extinction, a fade-out or an endemic infection (classes of
%   summary_stats_sirs, the same as the authors' Figure_6.m), 4 years.
%   Parameter sets:
%     paper      N0 = 1e5, 2 infected, R0 = 2, immunity 1 year: Table SI 3
%     grid       R0 = 1.3, 2, 3 with immunity of 90 days, 1 year, 3 years
%     start      10 infected instead of 2; N0 = 1e4 instead of 1e5
%   For each set and method: share of the three classes, p-value of the chi-square test
%   against SSA, KS distance on the peak (runs with an epidemic) and on the time of
%   extinction (runs that fade out), standard deviation of the peak.
%   Runs: 2000 for the paper set, 500 for the others. The 5000 SSA runs of the paper set
%   are in results/ssa_sirs_1e5_5000.mat (run_ensemble with seeds from 1 to 5000).
%   From the paper we have: Gillespie 25.20 / 46.68 / 28.12 %, JSF Omega = 1e3 24.76 / 47.74 / 27.50 %.
%   Saves results/exp03.mat, results/exp03.png (paper set) and results/exp03_sets.png

setup_paths();

% settings
nrun_paper = 2000;
nrun_sets = 500;
meths = sirs_methods({'SSA', 'JSF', 'HRSSA euler'}); % SSA first, it is the reference
tout = 0:4*365;

% parameter sets (one row each): label, N0, I0, R0, days of immunity
sets = {'paper', 1e5, 2, 2, 365};
for R0 = [1.3 2 3]
    for days = [90 365 3*365]
        if R0 == 2 && days == 365
            continue; % this is the paper set
        end
        sets(end + 1, :) = {sprintf('R_0 = %g, immunity %d d', R0, days), 1e5, 2, R0, days};
    end
end
sets(end + 1, :) = {'10 infected at start', 1e5, 10, 2, 365};
sets(end + 1, :) = {'N_0 = 10^4', 1e4, 2, 2, 365};

labels = {meths.label};
nm = numel(meths);
ns = size(sets, 1);

P = nan(nm, 3, ns);        % shares: methods x classes x sets
P_ci = nan(nm, 3, ns);
p_class = nan(nm, ns);     % chi-square test against SSA
D_peak = nan(nm, ns);      % KS distances against SSA
p_peak = nan(nm, ns);
D_ext = nan(nm, ns);
p_ext = nan(nm, ns);
sd_peak = nan(nm, ns);     % standard deviation of the peak
cpu = nan(nm, ns);         % mean time of a run (s)
S_all = cell(nm, ns);

for i = 1:ns
    % model of this set (gamma, births and deaths are always those of the paper)
    model = model_sirs(sets{i, 2});
    model.x0 = [sets{i, 2} - sets{i, 3}; sets{i, 3}; 0; 0];
    model.p.beta = sets{i, 4} * model.p.gamma;
    model.p.omega = 1 / sets{i, 5};

    if i == 1
        nrun = nrun_paper;
    else
        nrun = nrun_sets;
    end
    fprintf('\n%s (%d runs)\n', sets{i, 1}, nrun);

    for j = 1:nm
        if i == 1 && j == 1
            load('results/ssa_sirs_1e5_5000.mat', 'S'); % SSA runs of the paper set
        else
            o = meths(j).opts;
            o.tout = tout;
            % different seeds for each method
            S = run_ensemble(meths(j).fun, model, o, nrun, 1 + 1e5 * (j - 1), @summary_stats_sirs);
        end
        S_all{j, i} = S;
        [P(j, :, i), P_ci(j, :, i), n_j] = class_shares(S);
        cpu(j, i) = mean([S.cpu]);
        epidemic = ~strcmp({S.outcome}, 'early');
        fadeout = strcmp({S.outcome}, 'fadeout');
        peak = [S(epidemic).peak_value];
        t_ext = [S(fadeout).t_extinct];
        sd_peak(j, i) = std(peak);

        if j == 1
            n_ssa = n_j;
            peak_ssa = peak;
            t_ext_ssa = t_ext;
        else
            p_class(j, i) = class_test(n_ssa, n_j);
            r = compare_distributions(peak_ssa, peak);
            D_peak(j, i) = r.ks_D;
            p_peak(j, i) = r.ks_p;
            % with 90 days of immunity no epidemic fades out: nothing to compare
            if n_ssa(2) > 0 && n_j(2) > 0
                r = compare_distributions(t_ext_ssa, t_ext);
                D_ext(j, i) = r.ks_D;
                p_ext(j, i) = r.ks_p;
            end
        end
        fprintf('%-12s early %5.1f%%  fadeout %5.1f%%  endemic %5.1f%%  p %.3f | peak sd %.0f D %.3f p %.3f | t_ext D %.3f p %.3f | %.2f s\n', ...
                labels{j}, 100 * P(j, :, i), p_class(j, i), sd_peak(j, i), D_peak(j, i), p_peak(j, i), ...
                D_ext(j, i), p_ext(j, i), cpu(j, i));
    end
end
% with many comparisons a few p-values below 0.05 are expected by chance (Bonferroni)
alpha = 0.05 / ((nm - 1) * ns);   % we have 2 methods x 11 sets = 22 comparisons
fprintf('\ncomparisons with p < %.4f: %d on the classes, %d on the peak, %d on t_ext\n', ...
        alpha, sum(p_class(:) < alpha), sum(p_peak(:) < alpha), sum(p_ext(:) < alpha));

% save the results
save('results/exp03.mat', 'P', 'P_ci', 'p_class', 'D_peak', 'p_peak', 'D_ext', 'p_ext', ...
     'sd_peak', 'cpu', 'labels', 'sets', 'nrun_paper', 'nrun_sets', 'S_all');

% paper set: bars with the 95% interval with one group per class
figure;
class_bars(P(:, :, 1), P_ci(:, :, 1));
legend(labels, 'Location', 'northeast');
exportgraphics(gcf, 'results/exp03.png');

% alll the sets (one panel each)
figure('Position', [50 50 1400 900]);
tiledlayout('flow', 'TileSpacing', 'compact');
for i = 1:ns
    nexttile;
    class_bars(P(:, :, i), P_ci(:, :, i));
    title(sets{i, 1}, 'FontWeight', 'normal');
end
lg = legend(labels, 'Orientation', 'horizontal');
lg.Layout.Tile = 'south';
exportgraphics(gcf, 'results/exp03_sets.png');


function p = class_test(n1, n2)
% chi-square test: do the two methods have the same shares? n1, n2 counts (1 x 3)
N = [n1; n2];
N = N(:, sum(N, 1) > 0);               % some sets have only two classes
E = sum(N, 2) * sum(N, 1) / sum(N(:)); % expected counts if the shares are the same
% (degrees of freedom = number of classes - 1)
p = 1 - chi2cdf(sum((N(:) - E(:)).^2 ./ E(:)), size(N, 2) - 1);
end


function class_bars(P, P_ci)
% grouped bars (methods x classes) with the 95% interval
b = bar(100 * P');
hold on
for j = 1:size(P, 1)
    errorbar(b(j).XEndPoints, 100 * P(j, :), 100 * P_ci(j, :), 'k.', 'HandleVisibility', 'off');
end
hold off
xticks(1:3);
xticklabels({'early', 'fade-out', 'endemic'});
ylabel('% of runs');
ylim([0 100]);
grid on
end
