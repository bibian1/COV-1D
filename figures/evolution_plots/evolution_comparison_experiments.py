from sys import argv
from scipy import fftpack, stats
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
import matplotlib
import colorcet as cc

import seaborn as sns
import pandas as pd


plt.close("all")


import time
import sys
import os

import parameter_space as ps

"include the parameter space module of the simultion"
sys.path.insert(1, '/Users/quirienkrol/MSU/Projects/coarsening_snow/devel/COV1D/COV-1D/')

experimental_path_to_data = "/Users/quirienkrol/MSU/Projects/coarsening_snow/data/chord_lengths.txt"
experimental_data = pd.read_csv(experimental_path_to_data ,names = ["file_id", "ice_vol_frac", "mean_cl_ice", "mean_cl_ice_x", "mean_cl_ice_y", "mean_cl_ice_z", "mean_cl_pore", "mean_cl_pore_x", "mean_cl_pore_y", "mean_cl_pore_z", "mean_squared_cl_ice", "mean_squared_cl_ice_x", "mean_squared_cl_ice_y", "mean_squared_cl_ice_z", "mean_squared_cl_pore", "mean_squared_cl_pore_x", "mean_squared_cl_pore_y", "mean_squared_cl_pore_z"])
"plot for a series of distributions"
mu1_MMT017_list = np.array(experimental_data[ 1: 50].mean_cl_ice)
mu1_MMT020_list = np.array(experimental_data[ 52: 95].mean_cl_ice)
mu1_MMT017 = np.array([float(i) for i in mu1_MMT017_list])
mu1_MMT020 = np.array([float(i) for i in mu1_MMT020_list])
print(np.mean(mu1_MMT017))

N_017 = len(mu1_MMT017)
N_020 = len(mu1_MMT020)

print(N_017,N_020)

dt_017 = 8*60*60.0
dt_020 = 8*60*60.0*2

time_017 = linspace(0, dt_017*N_017, N_017 )
time_020 = linspace(0, dt_020*N_020, N_020 )
plt.figure(2)
plt.plot(time_017, mu1_MMT017[0]/mu1_MMT017,".", label ="MMT017 exp.")
# plt.plot(time_020, mu1_MMT020[0]/mu1_MMT020,"*",  label ="MMT020 exp.")

#density variation
# parameters_sim_list = [.5, .33, .16,.25]
# sim_id_list = [107, 108, 109, 132]

# plotname = "density_sweep"

# parameter_name = 'density'


#grainsize standard variation


# parameters_sim_list = [1e-7,1e-6, 5e-6, 1e-5, 1.9e-5, 2.4e-5,3.3e-5 ,6.9e-5, 9.7e-5, 2.2e-4 ]
# sim_id_list = [130, 129, 113, 108, 110, 111 ,112, 125,127, 126]

# plotname = "std_lg_sweep"

# parameter_name = 'std_lg'

# # #poresize standard variation

# parameters_sim_list = [1e-5, 1.9e-5, 3.0e-5, 4.2e-5, 4.8e-5,9.0e-5 ]
# sim_id_list = [114, 115, 116, 117, 118, 119]

# plotname = "std_lp_sweep"

# parameter_name = 'std_lp'

# # #alpha  variation

# parameters_sim_list = [1, .1, .01, .001]
# sim_id_list = [121, 122, 123, 124]

# plotname = "alpha_ratio_sweep"

# parameter_name = 'ratio_alphas'

#density variation
# parameters_sim_list = ["MMT017, static alpha = 1","MMT020, static alpha  = 1","MMT017, dyn alpha = .3","MMT020, dyn alpha  = .3","MMT017, dyn alpha = .75","MMT020, dyn alpha  = .75","MMT017, static alpha = .75","MMT017, static alpha  = .75","MMT017, static alpha  = .75","MMT017, static alpha  = .75","MMT017, static alpha  = .75"]
# sim_id_list = [138,139, 149,148, 150, 151, 159, 160]

parameters_sim_list = ["MMT017, static alpha = 1","MMT017, static alpha  = .8","MMT017, static alpha = .75","MMT017, static alpha  = .7","MMT017, static alpha = .5","MMT017, static alpha  = .3","MMT017, static alpha  = .2"]
sim_id_list = [138,159,153,162,161,157,163]

# parameters_sim_list = ["MMT020, static alpha = 1","MMT020, static alpha  = .8","MMT020, static alpha = .75","MMT020, static alpha  = .7","MMT020, static alpha = .5","MMT020, static alpha  = .3"]
# sim_id_list = [139,160,152,154,155,156]


plotname = "comp_experiments"

parameter_name = 'dataset_'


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



	plt.figure(2)
	plt.plot(time, Phi, marker = '.', markersize = 2, label = "dataset = %s"%str(parameters_sim_list[i]) )


	plt.figure(3)
	plt.plot(time*mu/tau, Phi,label = parameter_name+ "= %s"%str(parameters_sim_list[i]))





	plt.figure(4)
	plt.plot(time*mu/tau, v, marker = ".", label = parameter_name+ "= %s"%str(parameters_sim_list[i]))

plt.gca().set_prop_cycle(None)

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



	plt.figure(4)
	plt.plot(time*mu/tau, v_std,'--' , markersize = 2)



	# plt.figure(4)
	# plt.plot(time/tau, Phi_std)
	# # plt.plot(time/tau, Phi_p, "-.")

	# plt.xscale("log")
	# plt.yscale("log")
	# plt.figure(4)
	# plt.xlabel(r"time  $t/\tau$",fontsize = 18)
	# plt.ylabel(r"$\sigma(s)/\sigma{s}_0$",fontsize = 18)

	# plt.tight_layout()
	# plt.savefig("Phi_std_t_decay_sim_id%s.eps"%str(sim_id))
	# plt.xlim([0,1e8])
	# plt.ylim([.5e-4,1.1])

	# plt.figure(5)
	# plt.plot(time/tau*mu,Phi, label = "%s"%str(sim_id))
	# plt.xlabel(r"time $t \mu/\tau$",fontsize = 18)
	# plt.ylabel(r"$s/s0$",fontsize = 18)
	# plt.xscale("log")
	# plt.yscale("log")
	# # plt.figure(2)
	# # x = linspace(1,5e5,1e3)
	# # plt.plot(x*.5,x**(-1),"--",c = 'grey')
	# # plt.plot(x*1.5,x**(-1),"--",c = 'grey')
	# # plt.plot(x*3.5,x**(-1),"--",c = 'grey')
	# # plt.plot(x*0.03,x**(-1/2),"--",c = 'k')
	# # plt.plot(x*1.5,x**(-1/2),"--",c = 'k')
	# # plt.plot(x*3.5,x**(-1/2),"--",c = 'k')
	# # plt.plot(x*.01,x**(-2),"--",c = 'k')
	# # plt.plot(x*.1,x**(-2),"--",c = 'k')
	# # plt.plot(x*1,x**(-2),"--",c = 'k')
	# # plt.plot(x*.1,x**(-3),"--",c = 'k')
	# # plt.plot(x*1,x**(-3),"--",c = 'k')
	# # plt.plot(x*10,x**(-3),"--",c = 'k')
plt.figure(2)
plt.legend()

plt.xscale("log")
plt.yscale("log")

plt.xlabel(r"time  $t$",fontsize = 18)
plt.ylabel(r"$s/s_0$",fontsize = 18)

plt.tight_layout()
plt.savefig("expPhi_t_decay_sim_%s.eps"%plotname)

plt.figure(3)
plt.legend()

# plt.xscale("log")
# plt.yscale("log")

plt.xlabel(r"time  $t\mu/\tau$",fontsize = 18)
plt.ylabel(r"$s/s_0$",fontsize = 18)

plt.tight_layout()
plt.savefig("expPhi_t_tau_mu_decay_sim_%s.eps"%plotname)


plt.figure(4)
plt.legend()

plt.xscale("log")

plt.xlabel(r"time  $t\mu/\tau$",fontsize = 18)
plt.ylabel(r"$v$, std($v$) ",fontsize = 18)

plt.tight_layout()
plt.savefig("expVelocity_t_mu_tau_sim_%s.eps"%plotname)

plt.show()