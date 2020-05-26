from sys import argv
from scipy import fftpack, stats
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import parameter_space as ps



from chain_of_cells import Chain
from snow_cells import SnowCell

# plt.close("all")
# 
# alpha_distribution = "binary"
alpha_1 = 1
alpha_2 = 1
alpha_distribution = ['binary',alpha_1,alpha_2]

# alpha = 1e-2
# alpha_distribution = ['flat', alpha ]
cell_size = 1e-5
size_distribution = ['uniform']
# size_distribution = ['flat', cell_size]

N =12000
density = .4

average_grain_size = 1e-5
system_size = N/density*average_grain_size





list_of_distributions= ['uniform', 'lognormal', 'exponential', 'gamma']


for i in range(4):
	print(i,list_of_distributions[i])

	my_chain = Chain(N, system_size ,density, list_of_distributions[i] , alpha_distribution)

	list_snowcells = my_chain.snow_cells 
	dt = [0]

	L = my_chain.total_size
	l0 = L/N*density
	average_size = [l0]
	s0 =N/L/density

	s_k = [s0]

	time_t = [0]
	t_k = 0

	grain_size_distribution_init = []
	for i in list_snowcells:
		grain_size_distribution_init.append(i.grain_size)






	for k in range(1000):

		my_chain.integration()

		dt_k = my_chain.dt 
		t_k = t_k + dt_k
		time_t.append(t_k)


		l_p = list_snowcells[:]




		l_k = L/my_chain.chain_length*density
		s_k.append(my_chain.chain_length/L/density)



		if k%200 == 0:
			size_distribution_final = []

			for i in list_snowcells:
				size_distribution_final.append(i.pore_size)


		average_size.append( l_k )
		


	plt.figure(1)
	plt.plot(time_t, s_k/s0 , '-', marker = '.', label=my_chain.size_distribution_type)

	plt.figure(2)
	plt.hist(grain_size_distribution_init, 100, alpha = .3,label=my_chain.size_distribution_type)


plt.figure(1)
plt.legend()

plt.figure(2)
plt.legend()

plt.show()