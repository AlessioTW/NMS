# Jump-Switch-Flow in MATLAB

Our MATLAB version of Jump-Switch-Flow (JSF), the hybrid simulator of Germano et al. (2026),
J. Math. Biol. 92:93. We compare it with HRSSA, RSSA, the Gillespie direct method (SSA),
tau-leaping and the ODE.

In JSF a species is discrete up to a threshold Omega and continuous above it. HRSSA works on the reactions instead. It simulates the slow ones with RSSA and solves the fast ones as an ODE.

## Folders

- `JSF`: the JSF simulator
- `hrssa`: RSSA and HRSSA
- `simulators`: SSA, tau-leaping, ODE and `jsf_simulate`, which calls JSF
- `core`, `models`: model struct, SIRS and the small models of the paper
- `analysis`: many runs in parallel, statistics, comparison of two samples
- `experiments`: the scripts below, with the settings of the simulators in `sirs_methods`
- `results`: what the experiments save
- `tests`: automatic tests
- `validation`: runs of the authors' Python package, read by `exp02`

## How to run

It needs the Statistics and Machine Learning Toolbox and the Parallel Computing Toolbox
(we used R2026b). From the project folder:

```matlab
setup_paths
runtests('tests')
exp05_intervention
```

`run_all_results` runs the tests and all the experiments, about 17 hours with 6 workers.

## Experiments

- `exp01_simple_models`: all the simulators on birth-death, Lotka-Volterra and multiscale (30 min)
- `exp02_validate_authors`: our JSF against the authors' Python package (2 min)
- `exp03_sirs_classes`: JSF and HRSSA against SSA on 11 SIRS parameter sets (6 h)
- `exp04_thresholds`: error and time when the thresholds of JSF and HRSSA change (5 h)
- `exp05_intervention`: how much must transmission drop for the epidemic to die out? (30 min)
- `exp06_sirs_timing`: CPU time against population size (4 h)
- `exp07_large_network`: time and accuracy from 20 to 1560 reactions (70 min)
