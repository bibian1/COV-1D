import subprocess
import numpy as np


#alpha_values = [1, 0.1, 0.01, 0.005, 0.001, 0.0005, 0.0001, 0.00005, 0.00001]

# For the same mu as in theory
alpha_values = [2.87784966e-01, 4.80054256e-02, 8.00778762e-03, 1.33577948e-03, 
                2.22821447e-04, 3.71688576e-05, 6.20013914e-06, 1.03424554e-06,
                1.72522554e-07, 2.87784966e-08]

# alpha_values = [4.80054256e-09, 8.00778762e-10, 1.33577948e-10] 
# alpha_values = [2.22821447e-11, 3.71688576e-12, 6.20013914e-13]

# For experimental data
alphas_dataset = np.logspace(-2, -5, 10)

niter_old = 5000
niter_new = 42000

phi = 0.327
k_i = 2.3 
k_v = 2.4e-2 
g_min = (k_i*k_v*phi*(1-phi))/(k_v*phi + k_i*(1-phi))**2

# factors = np.logspace(np.log10(g_min), 0, 7)
factors = np.linspace(g_min, 1, 5)


for i, alpha in enumerate(alphas_dataset):
    subprocess.run([
        "python", "main.py",
        "--config", "MMT017.json",
        #"--Niter", str(niter_old),
        "--alpha_1", str(alpha),
        "--R_mf_factor", str(1),
        # "--grain_size_std", str(1e-4),
        # "--pore_size_std", str(1e-4),
        "--N", str(100),
        "--Niter", str(1500),
    ])


# for i, f in enumerate(factors):
#     subprocess.run([
#         "python", "main.py",
#         "--config", "MMT017.json",
#         "--R_mf_factor", str(f)
#     ])

# Binary alpha

# alpha_2 = [0.1, 0.01, 0.001, 0.0001]

# for i, alpha in enumerate(alpha_2):
#     subprocess.run([
#         "python", "main.py",
#         "--config", "MMT017.json",
#         "--N", str(2000), 
#         "--Niter", str(30000),
#         "--alpha_2", str(1e-5),
#         "--alpha_1", str(alpha),
#         "--alpha_distribution", "binary",
#         "--R_mf_factor", str(g_min)
#     ])
