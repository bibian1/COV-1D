from sys import argv
from scipy import fftpack, stats
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
import matplotlib
import colorcet as cc

import seaborn as sns
import parameter_space as ps
import pandas as pd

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
cell_size = 2e-5
size_distribution = ['uniform']
# size_distribution = ['flat', cell_size]

N = 2000
Niter = 10000
density = .3

average_grain_size = 5e-5
system_size = N/density*average_grain_size

plt.figure()
plt.figure()

figure=2

conservation = 'N'

list_of_distributions= ['uniform', 'lognormal', 'gamma',  'exponential']
# list_of_distributions= ['uniform', 'lognormal']

dist_legend= ['un', 'ln', 'g','ex' ]
# dist_legend= ['un','lg']


list_of_grain_sizes =[1e-5]


figure_counter = 3

colors = matplotlib.cm.get_cmap('cet_CET_D6')(np.linspace(0,1,Niter))
colors2 = matplotlib.cm.get_cmap('BrBG')(np.linspace(0,1,Niter))

simid = 0

for i in range(0,len(list_of_distributions)):

	sizedist = list_of_distributions[i]
	# print(list_of_distributions[i])



	for j in range(0,len(list_of_grain_sizes)):

		plt.figure()

		figure_counter += 2

		plt.title('%s'%list_of_distributions[i]+'nr. %f'%j)

		average_grain_size = list_of_grain_sizes[j]
		system_size = N/density*average_grain_size


		my_chain = Chain(N, system_size ,density, sizedist , alpha_distribution, conservation)

		list_snowcells = my_chain.snow_cells 
		dt = [0]

		L = my_chain.total_size
		l0 = L/N*density

		l_g = [o.grain_size for o in list_snowcells] 
		l_p = [o.pore_size for o in list_snowcells] 


		average_grain_size = [np.mean(l_g)]
		average_pore_size = [np.mean(l_p)]
		s0 =N/L/density

		s_k = [s0]

		time_t = [0]
		t_k = 0

		simid =+1



		for k in range(Niter):

			# my_chain.integration()

			my_chain.integration_temp()



			v_t =[o.velocity for o in list_snowcells]  
			v_av_t = np.mean(v_t)
			v_std_t = np.std(v_t)
			l_g = [o.grain_size for o in list_snowcells] 
			l_p = [o.pore_size for o in list_snowcells] 
			l_av_g = np.mean(l_g)
			l_av_p = np.mean(l_p)

			tau_t = l_av_g/v_std_t


			dt_k = my_chain.dt 
			t_k = t_k + dt_k
			time_t.append(t_k)



			if k%200 == 0:

				plt.figure(2)

				y,x = hist(l_g/l_av_g,50, density = True)[0],hist(l_g/l_av_g,50, density = True)[1]


				print(figure_counter)
				plt.figure(figure_counter)
				plt.plot(x[:-1], y, color = colors[k])

				plt.figure(3)

				y2,x2 = hist(l_p/l_av_p,50, density = True)[0],hist(l_p/l_av_p,50, density = True)[1]





				print(figure_counter+1)
				plt.figure(figure_counter+1)
				plt.plot(x2[:-1], y2, color = colors2[k])

				





				my_chain.save_chain_attributes(k, "results/distributions_size_dynamics/simid_00_" +str(simid) )



			average_grain_size.append( l_av_g )
			average_pore_size.append( l_av_p )
		



		plt.figure(1)
		plt.plot(time_t , average_grain_size[0]/np.array(average_grain_size) , '-', marker = '.', label= dist_legend[i]+ r", $l_g=$ " + "{0:.2e} ".format(average_grain_size[0]))
		
		plt.plot(time_t , average_pore_size[0]/np.array(average_pore_size) , '-', marker = '*', label= dist_legend[i]+ r", $l_p=$ " + "{0:.2e} ".format(average_pore_size[0]))
		# print("results to save, ", "distribution :", list_of_distributions[i],"size_0 = ", average_size[0], "time:" ,time_t,"size:" ,average_size)

		# plt.figure(2)	
		# plt.hist(grain_size_distribution_init, 100, alpha = .3,label=my_chain.size_distribution_type)


plt.figure(1)
plt.legend(loc = 1)



plt.show()