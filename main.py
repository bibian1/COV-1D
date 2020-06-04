from sys import argv
from scipy import fftpack, stats
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import parameter_space as ps


import chain_of_cells
from chain_of_cells import Chain
from snow_cells import SnowCell



import imp
imp.reload(chain_of_cells)

# plt.close("all")
# 
# alpha_distribution = "binary"
alpha_1 = 1
alpha_2 = .5
alpha_distribution = ['binary',alpha_1,alpha_2]

# alpha = 1e-2
# alpha_distribution = ['flat', alpha ]
cell_size = 1e-5
size_distribution = ['uniform']
# size_distribution = ['flat', cell_size]

N = 2000
density = .3

average_grain_size = 1e-5
system_size = N/density*average_grain_size



conservation = 'N'

list_of_distributions= ['uniform', 'lognormal', 'exponential', 'gamma']

list_of_grain_sizes =[1e-5]


for i in range(1):
	sizedist = 'lognormal'
	average_grain_size = list_of_grain_sizes[i]
	system_size = N/density*average_grain_size


	my_chain = Chain(N, system_size ,density, sizedist , alpha_distribution, conservation)

	list_snowcells = my_chain.snow_cells 
	dt = [0]

	L = my_chain.total_size
	l0 = L/N*density
	average_size = [l0]
	s0 =N/L/density

	s_k = [s0]

	time_t = [0]
	t_k = 0






	for k in range(20000):

		my_chain.integration()




		l_p = list_snowcells[:]




		l_k = L/my_chain.chain_length*density
		s_k.append(my_chain.chain_length/L/density)

		v_t =[o.velocity for o in list_snowcells]  
		v_av_t = np.mean(v_t)
		v_std_t = np.std(v_t)
		l_t = [o.grain_size for o in list_snowcells] 
		l_av_t = mean(l_t)

		tau_t = l_av_t/v_std_t


		dt_k = my_chain.dt 
		t_k = t_k + dt_k/tau_t
		time_t.append(t_k)



		# if k%200 == 0:
		# 	size_distribution_final = []

		# 	for i in list_snowcells:
		# 		size_distribution_final.append(i.pore_size)


		average_size.append( l_av_t )
	
	dsdt = np.diff(np.array(s_k))/np.diff(np.array(time_t))


	plt.figure(1)
	plt.plot(time_t , average_size[1]/np.array(average_size) , '-', marker = '.', label= r"$<l_g>=$ %s" %(str(my_chain.lg_av)) )

	# plt.figure(2)
	# plt.hist(grain_size_distribution_init, 100, alpha = .3,label=my_chain.size_distribution_type)


plt.figure(1)
plt.legend(loc = 2)

# plt.figure(2)
# plt.legend()

plt.show()