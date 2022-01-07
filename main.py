#!/usr/local/opt/python/bin/python3.6
from sys import argv
import numpy as np

# import seaborn as sns
import parameter_space as ps
import pandas as pd

import chain_of_cells
from chain_of_cells import Chain, modelChain
from snow_cells import SnowCell

import time
import sys
import os
import faulthandler

faulthandler.enable()



os.environ["NO_PROXY"]="*"


start_t = time.time()



sim_id = argv[1]

print(sim_id)

N = int(argv[2])
Niter = int(argv[3])

N_save_evolution = int(argv[4])#arg 4
N_save_distribution = int(argv[5]) #arg 5

density = float(argv[6]) #arg 6

integration_type = argv[7] 

size_distribution = argv[8] #arg 6
grain_size_0 = float(argv[9])
grain_size_std = float(argv[10])

pore_size_0 = float(argv[11])
pore_size_std = float(argv[12])


alpha_distribution, alpha_1, alpha_2 = [argv[13],float(argv[14]),float(argv[15])]
print("alphas are ", alpha_1,alpha_2)


misc = "parameterspace"


"building the chain of snow cells"
my_chain =modelChain(N)
# my_chain.some_random_function()
my_chain.setParameters(grain_size_0, grain_size_std, pore_size_0, pore_size_std ,size_distribution )
my_chain.setKinetics(alpha_distribution, alpha_1, alpha_2)

print("alphas reset" )


grain_size_0 = my_chain.lg_av
pore_size_0 = my_chain.lp_av
grain_size_std = my_chain.lg_std
pore_size_std = my_chain.lp_std



"supply metadata for bookkeeping"
metadata_file ="results/evolution/evolution_metadata.csv"
metadata = pd.read_csv(metadata_file)

last_entry = metadata.index[-1]
last_sim = metadata['sim_id'][last_entry]
sim_id = last_sim +1#arg 1

new_metadata = [sim_id, N, Niter,density,integration_type,size_distribution,grain_size_0,grain_size_std,size_distribution, pore_size_0,pore_size_std, alpha_distribution, alpha_1, misc]
metadata.loc[last_entry+1] = new_metadata
metadata.to_csv(metadata_file, index = False)


"results file evolution data"

results_file_evolution_data = "results/evolution/evolution_metadata_sim_id_%s.csv"%sim_id

"result distributions"

results_dir_distribution = "results/distributions_size_dynamics/simid_" +str(sim_id)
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








# plt.show()