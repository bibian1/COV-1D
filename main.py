#!/usr/bin/env python3
import json
import argparse
import pandas as pd
import csv
import os

from chain_of_cells import modelChain


parser = argparse.ArgumentParser()
parser.add_argument('--config', type=str, help='Path to JSON config file')
parser.add_argument('--N', type=int)
parser.add_argument('--Niter', type=int)
parser.add_argument('--N_save_evolution', type=int)
parser.add_argument('--N_save_distribution', type=int)
parser.add_argument('--density', type=float)
parser.add_argument('--size_distribution', type=str)
parser.add_argument('--grain_size_0', type=float)
parser.add_argument('--grain_size_std', type=float)
parser.add_argument('--pore_size_0', type=float)
parser.add_argument('--pore_size_std', type=float)
parser.add_argument('--alpha_distribution', type=str)
parser.add_argument('--alpha_1', type=float)
parser.add_argument('--alpha_2', type=float)
parser.add_argument('--g', type=float)
parser.add_argument('--model', type=str, choices=['A', 'B'])
args = parser.parse_args()

# run settings are given by run.py, the dataset json files only contain the dataset specific values
cfg = {'g': None, 'alpha_2': None, 'integration_type': 'N'}
if args.config:
    with open(args.config) as f:
        cfg.update(json.load(f))

# Manual args override config file values
for key, value in vars(args).items():
    if key != 'config' and value is not None:
        cfg[key] = value

locals().update(cfg)
#--------------

"building the chain of snow cells"
my_chain =modelChain(N)
my_chain.setParameters(grain_size_0, grain_size_std, pore_size_0, pore_size_std ,size_distribution, g, model )
my_chain.setKinetics(alpha_distribution, alpha_1, alpha_2)

misc = "model: " + model
if model == 'B':
	misc += ", g: " + str(my_chain.g)
if alpha_distribution == 'binary':
	misc += ", alpha_2: " + str(alpha_2)

print("alphas reset" )

# save the sampled values in the metadata, not the input values
grain_size_0 = my_chain.lg_av
pore_size_0 = my_chain.lp_av
grain_size_std = my_chain.lg_std
pore_size_std = my_chain.lp_std


"supply metadata for bookkeeping"

result_dir = "simulation_output/"
os.makedirs(result_dir, exist_ok=True)


metadata_file =result_dir+ "init_conditions_simulations.csv"

metafile_exists = os.path.isfile(metadata_file)

"create when it does not yet exist"
with open(metadata_file, "a", newline="") as f:
	writer = csv.writer(f)

	if not metafile_exists:
		writer.writerow(["sim_id", "chainlength", "N_iter", "density","integration_type", "dist_type_grain_size","l_g_0", "l_g_0_std","dist_type_pore_size", "l_p_0", "l_p_0_std","dist_type_attach_coeff", "alpha_fraction_0", "misc"])


"check last simulation number entry, produce new simulation id"
metadata = pd.read_csv(metadata_file)
if metadata.empty:
	sim_id = 0
else:
	sim_id = int(metadata['sim_id'].max()) + 1
print(f"New sim ID will be {sim_id}")

"create new metadata based on input"
new_metadata = [sim_id, N, Niter,density,integration_type,size_distribution,grain_size_0,grain_size_std,size_distribution, pore_size_0,pore_size_std, alpha_distribution, alpha_1, misc]
metadata = pd.concat([metadata, pd.DataFrame([new_metadata], columns = metadata.columns)])
metadata.to_csv(metadata_file, index = False)


"results file evolution data"
evolution_dir = result_dir + "evolution_of_averages"
os.makedirs(evolution_dir, exist_ok=True)

results_file_evolution_data = evolution_dir +"/evolution_metadata_sim_id_%s.csv"%sim_id

print("results meta data path: ", results_file_evolution_data)

"result distributions"

results_dir_distribution = result_dir + "distributions_size_dynamics/simid_" +str(sim_id)
os.makedirs(results_dir_distribution, exist_ok=True)
results_file_distribution = results_dir_distribution + "/simid_" +str(sim_id) + "_distr_"


"integration"

for i in range(0, Niter):

	my_chain.integration_size_conserving()

	if i%N_save_evolution == 0:
		my_chain.save_evolution_data(results_file_evolution_data)
	if i%N_save_distribution == 0:
		my_chain.save_chain_attributes(i, results_file_distribution)
