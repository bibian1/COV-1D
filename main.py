#!/usr/local/opt/python/bin/python3.6
#from sys import argv
import numpy as np
import json
import argparse

# import seaborn as sns
import parameter_space as ps
import pandas as pd
import csv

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


parser = argparse.ArgumentParser()
parser.add_argument('--config', type=str, help='Path to JSON config file')
parser.add_argument('--sim_id', type=int)
parser.add_argument('--N', type=int)
parser.add_argument('--Niter', type=int)
parser.add_argument('--N_save_evolution', type=int)
parser.add_argument('--N_save_distribution', type=int)
parser.add_argument('--density', type=float)
parser.add_argument('--integration_type', type=str)
parser.add_argument('--size_distribution', type=str)
parser.add_argument('--grain_size_0', type=float)
parser.add_argument('--grain_size_std', type=float)
parser.add_argument('--pore_size_0', type=float)
parser.add_argument('--pore_size_std', type=float)
parser.add_argument('--alpha_distribution', type=str)
parser.add_argument('--alpha_1', type=float)
parser.add_argument('--alpha_2', type=float)
#parser.add_argument('--misc', type=str)
args = parser.parse_args()

misc = "parameterspace"
cfg = {}
if args.config:
    with open(args.config) as f:
        cfg = json.load(f)

# Manual args override config file values
for key, value in vars(args).items():
    if key != 'config' and value is not None:
        cfg[key] = value

locals().update(cfg)
#--------------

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

result_dir = "../simulation_output/"
#create when it does not yet exist
os.makedirs(result_dir, exist_ok=True)


metadata_file =result_dir+ "init_conditions_simulations.csv"

metafile_exists = os.path.isfile(metadata_file)

"create when it does not yet exist"
with open(metadata_file, "a", newline="") as f:
	writer = csv.writer(f)

	if not metafile_exists:
		writer.writerow(["sim_id", "chainlength", "N_iter", "density","integration_type", "dist_type_grain_size","l_g_0", "l_g_0_std","dist_type_pore_size", "l_p_0", "l_p_0_std","dist_type_attach_coeff", "alpha_fraction_0", "misc"])
		#writer.writerow(["sim_id, chainlength, N_iter, density, integration_type, dist_type_grain_size, l_g_0, l_g_0_std, dist_type_pore_size, l_p_0, l_p_0_std, dist_type_attach_coeff, alpha_fraction_0, misc"])  # header
		#writer.writerow(["100,0,0,0.0, N,lognormal,1.0,1.0,lognormal,1.0,1.0,"+"['binary', 1, 1]"+",1.0, dummy"])  # A Dummy SIMULATION FILE, not an actual simullation



"check last simulation number entry, produce new simulatino id"
# metadata = pd.read_csv(metadata_file)
# try:
# 	last_entry = metadata.index[-1]
# 	#last_sim = metadata['sim_id'][last_entry]
# 	print(last_entry)
# 	sim_id = int(last_entry) +1#arg 1
# except IndexError:
# 	last_entry = 0 # first simulation
# 	sim_id = 0

# "create new metadata based on input"
# new_metadata = [sim_id, N, Niter,density,integration_type,size_distribution,grain_size_0,grain_size_std,size_distribution, pore_size_0,pore_size_std, alpha_distribution, alpha_1, misc]
# metadata.loc[last_entry+1] = new_metadata
# metadata.to_csv(metadata_file, index = False)


metadata = pd.read_csv(metadata_file)
try:
	sim_id = int(metadata['sim_id'].max()) + 1
	print(f"New ID will be {sim_id}")

except (ValueError, KeyError):
    sim_id = 0  # empty or missing column

"create new metadata based on input"
new_metadata = [sim_id, N, Niter, density, integration_type, size_distribution,
                grain_size_0, grain_size_std, size_distribution, pore_size_0,
                pore_size_std, alpha_distribution, alpha_1, misc]

new_row = pd.DataFrame([new_metadata], columns=metadata.columns)
metadata = pd.concat([metadata, new_row], ignore_index=True)
metadata.to_csv(metadata_file, index=False)

"results file evolution data"
evolution_dir = result_dir + "/evolution_of_averages"
if not os.path.exists(evolution_dir):
        os.makedirs(evolution_dir)

results_file_evolution_data = evolution_dir +"/evolution_metadata_sim_id_%s.csv"%sim_id

print("results meta data path: ", results_file_evolution_data)

"result distributions"

results_dir_distribution = result_dir + "/distributions_size_dynamics/simid_" +str(sim_id)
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






