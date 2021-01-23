#!/usr/local/opt/python/bin/python3.6
from sys import argv
import numpy as np

# import seaborn as sns
import parameter_space as ps
import pandas as pd

import chain_of_cells
from chain_of_cells import Chain
from snow_cells import SnowCell

import time
import sys
import os




start_t = time.time()



sim_id = argv[1]

print(sim_id)

N = int(argv[2])
Niter = int(argv[3])

N_save_evolution = int(argv[4])#arg 4
N_save_distribution = int(argv[5]) #arg 5

density = float(argv[6]) #arg 6

integration_type = argv[7] 

path_to_chordlengthdata = argv[8] #arg 6
grain_size_0 = float(argv[9])
grain_size_std = float(argv[10])

pore_size_0 = float(argv[11])
pore_size_std = float(argv[12])


alpha_distribution = [argv[13],float(argv[14]),float(argv[15])]
print("alphas are ", alpha_distribution[1],alpha_distribution[2])

alpha_1 = alpha_distribution[1]
alpha_2 = alpha_distribution[2]
misc = "parameterspace"




"building the chain of snow cells"
# my_chain = Chain(N, density, grain_size_0, grain_size_std, pore_size_0, pore_size_std ,size_distribution , alpha_distribution)
my_chain = Chain(100)
# my_chain.initiate_size_distribution_from_chordlengthdata( path_to_chordlengthdata )

grain_size_0 = my_chain.lg_av
pore_size_0 = my_chain.lp_av
grain_size_std = my_chain.lg_std
pore_size_std = my_chain.lp_std


"supply metadata for bookkeeping"
metadata_file ="results/evolution/chords/evolution_metadata_chords.csv"
metadata = pd.read_csv(metadata_file)

# last_entry = metadata.index[-1]
# last_sim = metadata['sim_id'][last_entry]
# sim_id = last_sim +1#arg 1
sim_id = 0



new_metadata = [sim_id, N, Niter,density,integration_type,size_distribution,grain_size_0,grain_size_std,size_distribution, pore_size_0,pore_size_std, alpha_distribution, alpha_1/alpha_2, misc]
metadata.loc[last_entry+1] = new_metadata
metadata.to_csv(metadata_file, index = False)



"results file evolution data"

results_file_evolution_data = "results/evolution/evolution_metadata_chords_sim_id_%s.csv"%sim_id

"result distributions"

results_dir_distribution = "results/chords_evolution/simid_" +str(sim_id)
if not os.path.exists(results_dir_distribution):
        os.makedirs(results_dir_distribution)
results_file_distribution = results_dir_distribution + "/simid_" +str(sim_id) + "_distr_"



"integration"

if integration_type == 'N':
	for i in range(0, Niter):

		my_chain.integration_size_conserving()

		if i%N_save_evolution == 0:
			my_chain.save_evolution_data(results_file_evolution_data)
		if i%N_save_distribution == 0:
			my_chain.save_chain_attributes(i, results_file_distribution)



if integration_type == 'mass':
	for i in range(0, Niter):

		my_chain.integration_mass_conserving()

		if i%N_save_evolution == 0:
			my_chain.save_evolution_data( results_file_evolution_data)
		if i%N_save_distribution == 0:
			my_chain.save_chain_attributes(i, results_file_distribution)












# N = 60000
# Niter = 6000
# density = .3

# average_grain_size = 5e-5
# system_size = N/density*average_grain_size

# plt.figure()
# # plt.figure()

# figure=2

# conservation = 'N'

# list_of_distributions= ['uniform', 'lognormal', 'gamma',  'exponential']

# dist_legend= ['un', 'ln', 'g','ex' ]
# dist_legend= ['g']


# list_of_grain_sizes =[1e-5]


# figure_counter = 3

# colors = matplotlib.cm.get_cmap('cet_CET_D6')(np.linspace(0,1,Niter))
# colors2 = matplotlib.cm.get_cmap('BrBG')(np.linspace(0,1,Niter))

# simid = 3

# for i in range(0,len(list_of_distributions)):

# 	sizedist = list_of_distributions[i]
# 	# print(list_of_distributions[i])



# 	for j in range(0,len(list_of_grain_sizes)):

# 		# plt.figure()

# 		figure_counter += 2

# 		plt.title('%s'%list_of_distributions[i]+'nr. %f'%j)

# 		average_grain_size = list_of_grain_sizes[j]
# 		system_size = N/density*average_grain_size


# 		my_chain = Chain(N, system_size ,density, sizedist , alpha_distribution, conservation)

# 		list_snowcells = my_chain.snow_cells 
# 		dt = [0]

# 		L = my_chain.total_size
# 		l0 = L/N*density

# 		l_g = [o.grain_size for o in list_snowcells] 
# 		l_p = [o.pore_size for o in list_snowcells] 


# 		average_grain_size = [np.mean(l_g)]
# 		average_pore_size = [np.mean(l_p)]
# 		s0 =N/L/density

# 		s_k = [s0]

# 		time_t = [0]
# 		t_k = 0

# 		simid += 1



# 		for k in range(Niter):

# 			# my_chain.integration()

# 			my_chain.integration_mass_conserving()
# 			# my_chain.integration_temp()



# 			v_t =[o.velocity for o in list_snowcells]  
# 			v_av_t = np.mean(v_t)
# 			v_std_t = np.std(v_t)
# 			l_g = [o.grain_size for o in list_snowcells] 
# 			l_p = [o.pore_size for o in list_snowcells] 
# 			l_av_g = np.mean(l_g)
# 			l_av_p = np.mean(l_p)

# 			tau_t = l_av_g/v_std_t


# 			dt_k = my_chain.dt 
# 			t_k = t_k + dt_k
# 			time_t.append(t_k)



# 			if k%200 == 0:
# 				print(k)

# 			# 	plt.figure(2)

# 			# 	y,x = hist(l_g/l_av_g,50, density = True)[0],hist(l_g/l_av_g,50, density = True)[1]


# 			# 	print(figure_counter)
# 			# 	plt.figure(figure_counter)
# 			# 	plt.plot(x[:-1], y, color = colors[k])

# 			# 	plt.figure(3)

# 			# 	y2,x2 = hist(l_p/l_av_p,50, density = True)[0],hist(l_p/l_av_p,50, density = True)[1]





# 			# 	print(figure_counter+1)
# 			# 	plt.figure(figure_counter+1)
# 			# 	plt.plot(x2[:-1], y2, color = colors2[k])

				





# 				my_chain.save_chain_attributes(k, "results/distributions_size_dynamics/simid_00_" +str(simid) + "insertion_validation_0_ " )



# 			average_grain_size.append( l_av_g )
# 			average_pore_size.append( l_av_p )
		



# 		plt.figure(1)
# 		plt.plot(time_t , average_grain_size[0]/np.array(average_grain_size) , '-', marker = '.', label= dist_legend[i]+ r", $l_g=$ " + "{0:.2e} ".format(average_grain_size[0]))
		
# 		# plt.plot(time_t , average_pore_size[0]/np.array(average_pore_size) , '-', marker = '*', label= dist_legend[i]+ r", $l_p=$ " + "{0:.2e} ".format(average_pore_size[0]))
# 		# print("results to save, ", "distribution :", list_of_distributions[i],"size_0 = ", average_size[0], "time:" ,time_t,"size:" ,average_size)

# 		# plt.figure(2)	
# 		# plt.hist(grain_size_distribution_init, 100, alpha = .3,label=my_chain.size_distribution_type)


# plt.figure(1)
# plt.legend(loc = 1)

# print(time.time() - start_t)

# plt.show()