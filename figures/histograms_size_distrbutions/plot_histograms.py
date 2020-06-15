from sys import argv
from scipy import fftpack, stats
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
import matplotlib
import colorcet as cc

import seaborn as sns
import pandas as pd

import parameter_space as ps



import time
import sys
import os

input_file = "/home/quirine/MSU/Projects/coarsening_snow/devel/COV1D/COV-1D/results/evolution/stuss_evolution_metadata_sim_id_1.csv"
input_file = "/home/quirine/MSU/Projects/coarsening_snow/devel/COV1D/COV-1D/results/evolution/evolution_metadata_sim_id_4.csv"

data = pd.read_csv(input_file, names = ['time','dt','grainsize','sigma_grainsize','poresize','sigma_poresize','attach_coeff','sigma_attach_coeff','velocity','sigma_velocity'])


lg = np.array(data.grainsize)
lp = np.array(data.poresize)

lp_std = np.array(data.sigma_poresize)
lg_std = np.array(data.sigma_grainsize)

v = np.array(data.velocity)
v_std = np.array(data.sigma_velocity)

alpha = np.array(data.attach_coeff)
alpha_std = np.array(data.sigma_attach_coeff)

time = np.array(data.time)

tau = lg[0]/v[0]

lstar = ps.D_v*ps.rho_v_av/ps.v_kin/(2*alpha[0])

mu =  lstar/lg[0]

Phi = lg[0]/lg
Phi_p = lp[0]/lp



plt.plot(time/tau, Phi)
plt.plot(time/tau, Phi_p, "-.")

plt.xscale("log")
plt.yscale("log")

plt.xlabel(r"time  $t/\tau$",fontsize = 18)
plt.ylabel(r"$s/s_0$",fontsize = 18)

plt.tight_layout()
plt.savefig("Phi_t_tau_decay.eps")

plt.show()


#todo: fit to model. l* is not constant over time. 

plt.plot(time/tau, Phi)

plt.xscale("log")
plt.yscale("log")

plt.xlabel(r"time  $t/\tau$",fontsize = 18)
plt.ylabel(r"$s/s_0$",fontsize = 18)

plt.tight_layout()
plt.savefig("Phi_decay.eps")


plt.show()