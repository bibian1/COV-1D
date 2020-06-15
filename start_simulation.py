import time
import sys
import os
import pandas as pd
import numpy as np


"start"
start_t = time.time()



"create new sim_id from old metadata file"
metadata_file ="results/evolution/evolution_metadata.csv"

misc = "distributions evolution for henning"

metadata = pd.read_csv(metadata_file)
last_entry = metadata.index[-1]
last_sim = metadata['sim_id'][last_entry]

sim_id = last_sim +1#arg 1

print(sim_id)

N = 300 #arg 1
Niter = 1600 #arg 2

N_save_evolution = 10 #arg 3
N_save_distribution = 500 #arg 4

density = .3 #arg 5
integration_type = 'N'

initial_size_distribution = 'lognormal' #arg 6
grain_size_0 = 1e-5



alpha_1 = 1
alpha_2 = .01
alpha_distribution = 'binary'


script = 'main.py'
program = 'python3'


arguments_list = [program,script,sim_id,N,Niter,N_save_evolution,N_save_distribution,density,\
	integration_type,initial_size_distribution,grain_size_0,alpha_1,alpha_2,alpha_distribution]


list1 = [program,script]
list2 = [sim_id,N,Niter,N_save_evolution,N_save_distribution,density, integration_type,initial_size_distribution,grain_size_0,alpha_1,alpha_2,alpha_distribution]



exec_script = program #+ ' ' + script #+ ' ' + str(sim_id) + ' ' + str(N) + ' ' + str(Niter) + ' ' + str(N_save_evolution) + ' ' +str(N_save_distribution) + ' ' +str(density) + ' ' + integration_type + ' ' + initial_size_distribution + ' ' +str(grain_size_0) + ' ' + str(alpha_1) + ' ' + str(alpha_2) + ' ' + alpha_distribution 

exec(exec_script)

























