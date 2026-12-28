%EXP02_VALIDATE_AUTHORS Our JSF against the authors' Python package jsf (exact sampler).
%
%   Same models, parameters, Omega and dt in the two codes. The runs of the package are in
%   validation/out/, written by
%       python validation/run_authors_jsf.py
%   Birth-death: extinction time. SIRS: share of early extinctions, then value and time of
%   the peak of the runs with an epidemic. KS test and Wasserstein-1 distance
%   (compare_distributions).
%   Saves results/exp02.mat

setup_paths();

% settings, the same as validation/run_authors_jsf.py
nrun_bd = 1000;
nrun_sirs = 1000;

% birth-death 'death': X0 = 100, T = 30, Omega = 10, dt = 0.01
bd = model_simple('death');
o_bd = struct('tout', [0 30], 'Omega', 10, 'dt', 0.01, 'max_cpu', Inf);

% SIRS: N0 = 1e5, 150 days (the peak is before), Omega = 1e3 (0 for C), dt = 0.01
sirs = model_sirs(1e5);
sirs.tspan = [0 150];
o_sirs = struct('tout', 0:150, 'Omega', [1e3; 1e3; 1e3; 0], 'dt', 0.01, 'max_cpu', Inf);

% our runs
S_bd = run_ensemble(@jsf_simulate, bd, o_bd, nrun_bd, 1, ...
                    @(tr, in) struct('t_ext', in.t_extinct(1)));
S_sirs = run_ensemble(@jsf_simulate, sirs, o_sirs, nrun_sirs, 1, @summary_stats_sirs);

% their runs
py_bd = readtable('validation/out/bd_death_exact.csv');
py_sirs = readtable('validation/out/sirs_exact.csv');

% comparison
bd_text = compare_distributions([S_bd.t_ext], py_bd.t_extinct);
ours = ~strcmp({S_sirs.outcome}, 'early');     % runs with an epidemic
theirs = py_sirs.peak_value >= 50;   % same limit we use in summary_stats_sirs
early = [mean(~ours), mean(~theirs)];
sirs_peak = compare_distributions([S_sirs(ours).peak_value], py_sirs.peak_value(theirs));
sirs_peak_time = compare_distributions([S_sirs(ours).peak_time], py_sirs.peak_time(theirs));
fprintf('birth-death, extinction time: KS D %.3f, p %.3f\n', bd_text.ks_D, bd_text.ks_p);
fprintf('SIRS, early extinctions:      ours %.3f, theirs %.3f\n', early);
fprintf('SIRS, value of the peak:      KS D %.3f, p %.3f\n', sirs_peak.ks_D, sirs_peak.ks_p);
fprintf('SIRS, time of the peak:       KS D %.3f, p %.3f\n', sirs_peak_time.ks_D, sirs_peak_time.ks_p);

% save the results
save('results/exp02.mat', 'bd_text', 'early', 'sirs_peak', 'sirs_peak_time', 'S_bd', 'S_sirs', ...
     'nrun_bd', 'nrun_sirs');
