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


print(ps.v_D, ps.k_eff1D)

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

N = 5000
Niter = 15000
density = .3

average_grain_size = 5e-5
system_size = N/density*average_grain_size

plt.figure()
plt.figure()

figure=2

conservation = 'N'

list_of_distributions= ['uniform', 'lognormal', 'exponential', 'gamma']

dist_legend= ['un', 'ln', 'ex', 'g']

list_of_grain_sizes =[1e-5,2e-5,3e-5]


figure_counter = 2

for i in range(0,len(list_of_distributions)):

	sizedist = list_of_distributions[i]
	print(list_of_distributions[i])



	for j in range(0,len(list_of_grain_sizes)):

		plt.figure()

		figure_counter += 1

		plt.title('%s'%list_of_distributions[i]+'nr. %f'%j)

		average_grain_size = list_of_grain_sizes[j]
		system_size = N/density*average_grain_size


		my_chain = Chain(N, system_size ,density, sizedist , alpha_distribution, conservation)

		list_snowcells = my_chain.snow_cells 
		dt = [0]

		L = my_chain.total_size
		l0 = L/N*density

		l_t = [o.grain_size for o in list_snowcells] 



		average_size = [np.mean(l_t)]
		s0 =N/L/density

		s_k = [s0]

		time_t = [0]
		t_k = 0



		for k in range(Niter):

			# my_chain.integration()

			my_chain.integration_temp()




			l_p = list_snowcells[:]




			l_k = L/my_chain.chain_length*density
			s_k.append(my_chain.chain_length/L/density)

			v_t =[o.velocity for o in list_snowcells]  
			v_av_t = np.mean(v_t)
			v_std_t = np.std(v_t)
			l_t = [o.grain_size for o in list_snowcells] 
			l_av_t = np.mean(l_t)

			tau_t = l_av_t/v_std_t


			dt_k = my_chain.dt 
			t_k = t_k + dt_k/tau_t
			time_t.append(t_k)



			if k%2000 == 0:

				plt.figure(2)

				y,x = hist(log(l_t),50)[0],hist(log(l_t),50)[1]

				print(figure_counter)
				plt.figure(figure_counter)
				plt.plot(x[:-1], y)



			average_size.append( l_av_t )
		



		plt.figure(1)
		plt.plot(time_t , average_size[0]/np.array(average_size) , '-', marker = '.', label= dist_legend[i]+ r" $l=$ " + "{0:.2e} ".format(average_size[0]))

		# plt.figure(2)
		# plt.hist(grain_size_distribution_init, 100, alpha = .3,label=my_chain.size_distribution_type)


plt.figure(1)
plt.legend(loc = 1)



plt.show()