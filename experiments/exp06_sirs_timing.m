%EXP06_SIRS_TIMING CPU time against population size for the SIRS (SI 4D, Fig. SI 11B).
%
%   Methods: SSA, tau-leaping (tau = 0.01 and 0.1) and JSF (Omega = 10, 1e3, 1e5,
%   dt = 0.01) as in the paper, plus HRSSA and RSSA.
%   N0 = 10^2, 10^2.5, ..., 10^6 and 4*365 days as in the authors' Figure_7b.m, mean CPU
%   time with 95% interval over 20 runs (they use 1000).
%   When one run takes more than 300 s the method is stopped at that population.
%   Saves results/exp06.mat and results/exp06.png

setup_paths();

% settings
pop = round(10.^(2:0.5:6));   % population sizes N0
nrun = 20;                    % runs per point
max_run = 300;                % longest run (s)

hopts = hrssa_default_opts(model_sirs(1e2));
heuler = hopts;
heuler.ode = 'euler';         % same solver and same step (0.01) as JSF

% methods to time: label, simulator, options (Omega = 0 for the counter C)
meths = {
    'SSA',              @ssa_direct,     struct()
    'tau-leap 0.01',    @tau_leap,       struct('tau', 0.01)
    'tau-leap 0.1',     @tau_leap,       struct('tau', 0.1)
    'JSF \Omega=10',    @jsf_simulate,   struct('Omega', 1e1 * [1; 1; 1; 0], 'dt', 0.01)
    'JSF \Omega=10^3',  @jsf_simulate,   struct('Omega', 1e3 * [1; 1; 1; 0], 'dt', 0.01)
    'JSF \Omega=10^5',  @jsf_simulate,   struct('Omega', 1e5 * [1; 1; 1; 0], 'dt', 0.01)
    'HRSSA',            @hrssa_simulate, hopts
    'HRSSA euler',      @hrssa_simulate, heuler
    'RSSA',             @rssa_simulate,  hopts
    };

% timing, one row per method and one column per population size
nm = size(meths, 1);
T_mean = nan(nm, numel(pop));   % NaN where we have no measure (the plot skips it)
T_ci = nan(nm, numel(pop));
for j = 1:nm
    for i = 1:numel(pop)
        model = model_sirs(pop(i));
        opts = meths{j, 3};
        opts.tout = [0 4*365];
        opts.max_cpu = max_run;
        % one run to see if the method is still below max_run
        opts.seed = 0;
        [~, info] = meths{j, 2}(model, opts);
        if info.aborted
            fprintf('%-16s N0 = %8d   more than %g s, stopped\n', meths{j, 1}, pop(i), max_run);
            break;
        end
        T = time_simulator(meths{j, 2}, model, opts, nrun);
        T_mean(j, i) = T.mean;
        T_ci(j, i) = T.ci;
        fprintf('%-16s N0 = %8d   %9.3f +- %.3f s\n', meths{j, 1}, pop(i), T.mean, T.ci);
    end
end

% save the results
labels = meths(:, 1);
save('results/exp06.mat', 'pop', 'T_mean', 'T_ci', 'labels', 'nrun');

% plot (with log scales as Fig. SI 11B) one colour per family of methods
styles = {
    'SSA',             [0 0 0],          '-o'
    'tau-leap 0.01',   [0.85 0.45 0.10], '-o'
    'tau-leap 0.1',    [0.85 0.45 0.10], '--s'
    'JSF \Omega=10',   [0.10 0.35 0.75], ':d'
    'JSF \Omega=10^3', [0.10 0.35 0.75], '-o'
    'JSF \Omega=10^5', [0.10 0.35 0.75], '--s'
    'HRSSA',           [0.15 0.60 0.30], '--s'
    'HRSSA euler',     [0.15 0.60 0.30], '-o'
    'RSSA',            [0.5 0.5 0.5],    '--s'
    };
figure('Position', [100 100 900 600]);
for j = 1:nm
    errorbar(pop, T_mean(j, :), T_ci(j, :), styles{j, 3}, 'Color', styles{j, 2}, ...
             'LineWidth', 1.2, 'DisplayName', labels{j});
    hold on
end
set(gca, 'XScale', 'log', 'YScale', 'log');
xlabel('population size N_0');
ylabel('mean CPU time per run (s)');
title('SIRS, 4 years');
legend('Location', 'eastoutside');
grid on
exportgraphics(gcf, 'results/exp06.png');
