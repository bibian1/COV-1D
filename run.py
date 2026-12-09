import subprocess
import sys
import numpy as np


dataset = "MMT017.json"

# run settings, every value can be changed per run in the sweeps below
settings = {
    'N': 3000,
    'Niter': 40000,
    'N_save_evolution': 10,
    'N_save_distribution': 100,
    'size_distribution': 'lognormal',
    'alpha_distribution': 'uniform',
}

def run(**changes):
    s = dict(settings, **changes)
    args = [x for k, v in s.items() for x in ("--" + k, str(v))]
    subprocess.run([sys.executable, "main.py", "--config", dataset, *args])


alpha_values = np.logspace(-7, -2, 11)

# For the same mu as in theory
# alpha_values = [2.87784966e-01, 4.80054256e-02, 8.00778762e-03, 1.33577948e-03,
#                 2.22821447e-04, 3.71688576e-05, 6.20013914e-06, 1.03424554e-06,
#                 1.72522554e-07, 2.87784966e-08]


# For experimental data
alphas_dataset = np.logspace(-2, -5, 10)

phi = 0.327
k_i = 2.3
k_v = 2.4e-2
g_min = (k_i*k_v*phi*(1-phi))/(k_v*phi + k_i*(1-phi))**2
factors = np.linspace(g_min, 1, 5)

# Sweep model A

for alpha in alpha_values:
    run(model = "A", alpha_1 = alpha)

# for f in factors:
#     run(g = f)

# Binary alpha

# alpha_2 = [0.1, 0.01, 0.001, 0.0001]

# for alpha in alpha_2:
#     run(N = 2000, Niter = 30000, alpha_distribution = "binary", alpha_1 = alpha, alpha_2 = 1e-5, g = g_min)
