"""Runs the authors' jsf package (Germano et al. 2026) on two of our models and saves the
CSV files that experiments/exp02_validate_authors.m reads.

Install the package first:   pip install python-libsbml git+https://github.com/DGermano8/jsf
Run from the project folder: python validation/run_authors_jsf.py

Output (one row per run):
  validation/out/bd_death_exact.csv  t_extinct
  validation/out/sirs_exact.csv      peak_time, peak_value
"""
import csv
import random

import jsf

# number of runs, the same as in exp02_validate_authors.m
NRUN_BD = 1000
NRUN_SIRS = 1000


def make_stoich(reactants, products):
    """Stoichiometry in the format of the package: one row per reaction, one column per species."""
    nu = [[p - r for r, p in zip(rr, pp)] for rr, pp in zip(reactants, products)]
    # DoDisc = 1: every species may become discrete
    return {'nu': nu, 'nuReactant': reactants, 'nuProduct': products,
            'DoDisc': [1] * len(reactants[0])}


def write_csv(path, header, rows):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


# birth-death 'death' (SI 2): alpha = 0.5, beta = 1, X0 = 100, T = 30, Omega = 10, dt = 0.01
rates = lambda x, t: [0.5 * x[0], 1.0 * x[0]]
stoich = make_stoich([[1], [1]], [[2], [0]])
config = {'dt': 0.01, 'EnforceDo': [0], 'SwitchingThreshold': [10]}
rows = []
for k in range(NRUN_BD):
    random.seed(k + 1)  # the package uses Python's random module
    xs, ts = jsf.jsf([100], rates, stoich, 30.0, config=config, method='exact')
    # first time X reaches 0
    t_ext = next(t for t, x in zip(ts, xs[0]) if x <= 0)
    rows.append([t_ext])
write_csv('validation/out/bd_death_exact.csv', ['t_extinct'], rows)


# SIRS with demography, parameters of the paper, N0 = 1e5, I0 = 2, 150 days (the peak is
# before), Omega = 1e3, dt = 0.01
beta, gamma, omega = 2 / 7, 1 / 7, 1 / 365
kappa = mu = 1 / (85 * 365)


def sirs_rates(x, t):
    s, i, r = x
    n = s + i + r
    return [beta * s * i / n, gamma * i,
            kappa * s, kappa * i, kappa * r,
            mu * s, mu * i, mu * r,
            omega * r]


# columns S, I, R; rows: infection, recovery, three births, three deaths, waning immunity
reactants = [[1, 1, 0], [0, 1, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1],
             [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 1]]
products = [[0, 2, 0], [0, 0, 1], [2, 0, 0], [1, 1, 0], [1, 0, 1],
            [0, 0, 0], [0, 0, 0], [0, 0, 0], [1, 0, 0]]
stoich = make_stoich(reactants, products)
config = {'dt': 0.01, 'EnforceDo': [0, 0, 0], 'SwitchingThreshold': [1000, 1000, 1000]}
rows = []
for k in range(NRUN_SIRS):
    random.seed(k + 1)
    xs, ts = jsf.jsf([1e5 - 2, 2, 0], sirs_rates, stoich, 150.0, config=config, method='exact')
    # infected once a day, as in our runs
    infected = []
    j = 0
    for day in range(151):
        while j + 1 < len(ts) and ts[j + 1] <= day:
            j += 1
        infected.append(xs[1][j])
    peak = max(infected)
    rows.append([infected.index(peak), peak])
write_csv('validation/out/sirs_exact.csv', ['peak_time', 'peak_value'], rows)
