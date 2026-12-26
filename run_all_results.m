%RUN_ALL_RESULTS Runs the tests and all the experiments.
%
%   Run it from the project folder. It takes about 17 hours with 6 workers, every
%   experiment can also be run alone after setup_paths:
%     tests                   JSF, SSA, tau-leaping, RSSA and HRSSA              2 min
%     exp01_simple_models     all the simulators on the small models             30 min
%     exp02_validate_authors  our JSF against the authors' Python package        2 min
%     exp03_sirs_classes      JSF and HRSSA against SSA on 11 parameter sets     6 h
%     exp04_thresholds        error and time against the thresholds              5 h
%     exp05_intervention      extinction when beta drops at day 100              30 min
%     exp06_sirs_timing       CPU time against population size                   4 h
%     exp07_large_network     time and accuracy from 20 to 1560 reactions        70 min

setup_paths();
disp(table(runtests('tests')));

clear
exp01_simple_models

clear
exp02_validate_authors

clear
exp03_sirs_classes

clear
exp04_thresholds

clear
exp05_intervention

clear
exp06_sirs_timing

clear
exp07_large_network
