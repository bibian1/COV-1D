from sys import argv
from scipy import fftpack, stats
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
import matplotlib
import colorcet as cc

import pandas as pd
import parameter_space as ps


plt.close("all")


import time
import sys
import os



# "include the parameter space module of the simultion"
# sys.path.insert(1, '/Users/quirienkrol/MSU/Projects/coarsening_snow/devel/COV1D/COV-1D/')

# import parameter_space as ps

# "plot for a series of distributions"


# #density variation
# parameters_sim_list = [.5, .33, .16]
# sim_id_list = [163, 108, 109]

# plotname = "density_sweep"

# parameter_name = 'density'


# #grainsize standard variation


# parameters_sim_list = [1e-7,1e-6, 5e-6, 1e-5, 1.9e-5, 2.4e-5,3.3e-5 ,6.9e-5, 9.7e-5, 2.2e-4 ]
# sim_id_list = [130, 129, 113, 108, 110, 111 ,112, 125,127, 126]

# plotname = "std_lg_sweep"

# parameter_name = 'std_lg'

# # #poresize standard variation

# parameters_sim_list = [2e-6,1e-5, 1.9e-5, 3.0e-5, 4.2e-5, 4.8e-5,9.0e-5 ]
# sim_id_list = [143,114, 115, 116, 117, 118, 119]

# plotname = "std_lp_sweep"

# parameter_name = 'std_lp'

sim_id_list = [ 224,225, 226, 227, 228, 233]
sim_id_list = np.arange(240,248,1)

parameters_sim_list = np.zeros(len(sim_id_list))


plotname = "parameter correction"

parameter_name = 'par_cor'





# # #alpha  variation

# parameters_sim_list = [1, .1, .01, .001]
# sim_id_list = [121, 122, 123, 124]

# plotname = "alpha_ratio_sweep"

# parameter_name = 'ratio_alphas'

#density variation
# parameters_sim_list = ["MMT020","MMT017"]
# sim_id_list = [132,133]

# plotname = "comp_experiments"

# parameter_name = 'dataset_'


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



	plt.figure(1)
	plt.plot(time, Phi, marker = '.', markersize = 2, label = parameter_name+ "= %s"%str(parameters_sim_list[i]) )


	plt.figure(2)
	plt.plot(time*mu/tau, Phi,label = parameter_name+ "= %s"%str(parameters_sim_list[i]))





	plt.figure(3)
	plt.plot(time, v, marker = ".", label = parameter_name+ "= %s"%str(parameters_sim_list[i]))


	plt.figure(4)
	plt.plot(time, lg_std , marker = ".", label = parameter_name+ "= %s"%str(parameters_sim_list[i]))


	plt.figure(5)
	plt.plot(time, lp_std , marker = ".", label = parameter_name+ "= %s"%str(parameters_sim_list[i]))


	plt.figure(6)
	plt.plot(time, alpha , marker = ".", label = parameter_name+ "= %s"%str(parameters_sim_list[i]))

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



	plt.figure(3)
	plt.plot(time, v_std,'--' , markersize = 2)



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
plt.figure(1)
plt.legend()

plt.xscale("log")
plt.yscale("log")

plt.xlabel(r"time  $t$",fontsize = 18)
plt.ylabel(r"$s/s_0$",fontsize = 18)

plt.tight_layout()
plt.savefig("Phi_t_decay_sim_%s.eps"%plotname)

plt.figure(2)
x = mu/tau*np.linspace(1,int(1e12),int(1e3))
plt.plot(x,.0025*x**(-1/2),"--",c = 'k')

plt.legend()

plt.xscale("log")
plt.yscale("log")

plt.xlabel(r"time  $t\mu/\tau$",fontsize = 18)
plt.ylabel(r"$s/s_0$",fontsize = 18)

plt.tight_layout()
plt.savefig("Phi_t_tau_mu_decay_sim_%s.eps"%plotname)


plt.figure(3)
plt.legend()

plt.xscale("log")

plt.xlabel(r"time  $t$",fontsize = 18)
plt.ylabel(r"$v$, std($v$) ",fontsize = 18)

plt.tight_layout()
plt.savefig("velocity_t_mu_tau_sim_%s.eps"%plotname)

plt.figure(4)
plt.legend()

plt.xscale("log")

plt.xlabel(r"time  $t$",fontsize = 18)
plt.ylabel(r"$\sigma(\ell_g)$ ",fontsize = 18)

plt.tight_layout()
plt.savefig("sigma_lg_t_sim_%s.eps"%plotname)

plt.figure(5)
plt.legend()

plt.xscale("log")

plt.xlabel(r"time  $t$",fontsize = 18)
plt.ylabel(r"$\sigma(\ell_p)$ ",fontsize = 18)

plt.tight_layout()
plt.savefig("sigma_lp_t_sim_%s.eps"%plotname)

plt.figure(6)
plt.legend()

plt.xscale("log")

plt.xlabel(r"time  $t$",fontsize = 18)
plt.ylabel(r"$\alpha$ ",fontsize = 18)

plt.tight_layout()
plt.savefig("alpha_lp_t_sim_%s.eps"%plotname)

plt.show()