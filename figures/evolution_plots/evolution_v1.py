from sys import argv
from scipy import fftpack, stats
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
import matplotlib
import colorcet as cc
from matplotlib import colors
import pandas as pd
import parameter_space as ps


plt.close("all")


import time
import sys
import os


sim_id_list = [427,428,430, 432, 433]

#orientation
sim_id_list = np.arange(454,465,1)

# #uniform
# sim_id_list = np.arange(487,498,1)

# #binary
sim_id_list = np.arange(509,520,1)
sim_id_list = np.arange(522,532,1)


parameters_sim_list = np.zeros(len(sim_id_list))


plotname = "parameter correction"

parameter_name = ''

fig1, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=[15,5], sharey = True)


for i in range(len(sim_id_list)):
	sim_id = sim_id_list[i]
	input_file = "../../results/evolution/evolution_metadata_sim_id_%s.csv"%str(sim_id)
	data = pd.read_csv(input_file, names = ['time','dt','grainsize','sigma_grainsize','poresize','sigma_poresize','attach_coeff','sigma_attach_coeff','velocity','sigma_velocity'])

	lg = np.array(data.grainsize)
	lp = np.array(data.poresize)

	lp_std = np.array(data.sigma_poresize)
	lg_std = np.array(data.sigma_grainsize)

	v = np.array(data.velocity)
	v_std = np.array(data.sigma_velocity)

	alpha = np.array(data.attach_coeff)


	alpha_std = np.array(data.sigma_attach_coeff)
	parameters_sim_list[i] = alpha[0]

	"substract the first time"

	time = np.array(data.time)-np.array(data.time)[0]



	"get simulation parameters, for now we keep all physical parameters including temperature the same"
	v0 = 2.1e-9
	tau = lg[0]/v0
	lstar = 2*ps.D_v*ps.rho_v_av/ps.v_kin/(alpha[0])/ps.rho_i


	mu =  lstar/lp[0]
	print(lstar, mu, tau)

	Phi = lg[0]/lg

	Phi_std = lg_std[0]/lg_std

	Phi_p = lp[0]/lp

	print(mean(alpha))




	im1 = ax1.scatter(time, Phi,c = alpha, s=2, cmap = 'terrain',norm=colors.LogNorm())




	im2 = ax2.scatter(time/tau, Phi,c = alpha,  s=2,cmap = 'terrain',norm=colors.LogNorm())
	# plt.scatter(time*mu/tau, Phi,s = v_std/1000,c = alpha, cmap = 'YlGnBu',norm=colors.LogNorm())

	# plt.xlim([1e-6,1e1])  
	

	im3 = ax3.scatter(time*mu/tau, Phi,c = alpha,  s=2,cmap = 'terrain',norm=colors.LogNorm())
	# plt.scatter(time*mu/tau, Phi,s = v_std/1000,c = alpha, cmap = 'YlGnBu',norm=colors.LogNorm())
	im1.set_clim(0.00001, 1e2) 
	im2.set_clim(0.00001, 1e2) 
	im3.set_clim(0.00001, 1e2) 
	# plt.xlim([1e-6,1e1])  

	# plt.plot(time/tau, Phi,label = parameter_name+ "= %s"%str(parameters_sim_list[i]))

ax1.set_xscale('log') 
ax1.set_yscale('log') 
ax1.set_ylim([2e-5,1.3e0])
ax1.set_xlim(1e5,1e17)
ax1.grid()


cbar = fig1.colorbar(im3, ax=ax3)
cbar.ax.set_title(r"$\alpha$")


ax1.set_xlim(1e5,1e17)

ax2.set_xscale('log')
ax2.set_xlim(1e-1,1e13)
ax2.grid()
ax3.set_xscale('log')
ax3.set_xlim(1e-7,1e4)
ax3.grid()


# ax1.set_yscale('log')
# ax1.set_xscale('log')
# ax2.set_xscale('log')
# ax3.set_xscale('log')
# plt.xscale("log")
# plt.yscale("log")

# plt.xlabel(r"time  $t\mu/\tau$",fontsize = 18)
ax1.set_ylabel(r"$s/s_0$",fontsize = 18)
ax1.set_xlabel(r"time  $t$",fontsize = 18)
ax2.set_xlabel(r"time  $t/\tau$",fontsize = 18)
ax3.set_xlabel(r"time  $\mu t/\tau$",fontsize = 18)

# plt.tight_layout()
# plt.savefig("Phi_t_tau_mu_decay_sim_%s.eps"%plotname)


# plt.figure(3)
# # plt.legend()

# plt.xscale("log")

# plt.xlabel(r"time  $t$",fontsize = 18)
# plt.ylabel(r"$v$, std($v$) ",fontsize = 18)

# plt.tight_layout()
# plt.savefig("velocity_t_mu_tau_sim_%s.eps"%plotname)

# plt.figure(4)
# plt.legend()

# plt.xscale("log")

# plt.xlabel(r"time  $t$",fontsize = 18)
# plt.ylabel(r"$\sigma(\ell_g)$ ",fontsize = 18)

# plt.tight_layout()
# plt.savefig("sigma_lg_t_sim_%s.eps"%plotname)

# plt.figure(5)
# plt.legend()

# plt.xscale("log")

# plt.xlabel(r"time  $t$",fontsize = 18)
# plt.ylabel(r"$\sigma(\ell_p)$ ",fontsize = 18)

# plt.tight_layout()
# plt.savefig("sigma_lp_t_sim_%s.eps"%plotname)

# plt.figure(6)
# plt.legend()

# plt.xscale("log")

# plt.xlabel(r"time  $t$",fontsize = 18)
# plt.ylabel(r"$\alpha$ ",fontsize = 18)
# plt.yscale("log")


# plt.figure(7)


# plt.xscale("log")
# plt.yscale("log")
# plt.xlabel(r"time  $t$",fontsize = 18)
# plt.ylabel(r"$s/s_0$ ",fontsize = 18)


plt.tight_layout()
plt.savefig("coarsening_binary_alpha.eps")

plt.show()