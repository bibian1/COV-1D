import time
import sys
import os
import pandas as pd
import numpy as np
import subprocess as sp


"start"
start_t = time.time()



"create new sim_id from old metadata file"
#metadata_file ="../../simulation_output/results/evolution/evolution_metadata.csv"
metadata_file = "../simulation_output/evolution_metadata.csv"

misc = "lets get things on the road"
print("reading metadata")


metadata = pd.read_csv(metadata_file)
last_entry = metadata.index[-1]
last_sim = metadata['sim_id'][last_entry]
print('last simulation', last_entry)
sim_id = int(last_sim) + 1#arg 1

print(sim_id)

N = 1000 #arg 2
Niter = 3000 #arg 3

N_save_evolution = 10 #arg 4
N_save_distribution = 200 #arg 5

density = .28 #arg 6
integration_type = 'N'  #arg 7



# initial_size_distribution = 'lognormal' #arg 6
# grain_size_0 = 1e-5  #arg 9
# grain_size_std = 1e-5 #arg 10
# pore_size_0 = 2.0e-5  #arg 11
# pore_size_std = 2.0e-4 #arg 12







#MMT017 - Experimental dataset
initial_size_distribution = 'lognormal' #arg 6
grain_size_0 = 1.8e-4  #arg 9
grain_size_std = np.sqrt(5.0e-8-grain_size_0**2)  #arg 10
pore_size_0 = 3.7e-4  #arg 11
pore_size_std = np.sqrt(2.5e-7-pore_size_0**2) #arg 12

#MMT020 - Experimental dataset
# initial_size_distribution = 'lognormal' #arg 6
# grain_size_0 = 1.3e-4  #arg 9
# grain_size_std = np.sqrt(2.6e-8-grain_size_0**2)  #arg 10
# pore_size_0 = 4.3e-4  #arg 11
# pore_size_std = np.sqrt(3.7e-7-pore_size_0**2) #arg 12

density = grain_size_0/(grain_size_0+pore_size_0)

alpha_1 = 1 #arg 14
alpha_2 = 1 #arg 15	
alpha_distribution = 'orientation'  #arg 13
alpha_distribution = 'uniform'  #arg 13
alpha_distribution = 'binary'  #arg 13



script = 'main.py'
program = 'python'


alphas = [1, .5, .1,.05,.01, .005, .001, .0005, .0001, .00005, .00001 ]
alphas = [1.0, 0.5 ]
alpha_2 =  1e-5
alphas = [1.0, .5]


print("lets move some 0's and 1's ")

for i in alphas:
    print(i)

    alpha_1 = i
    arguments_list = [program,script,sim_id,N,Niter,N_save_evolution,N_save_distribution,density,\
    	integration_type,initial_size_distribution,grain_size_0,alpha_1,alpha_2,alpha_distribution]


    list1 = [program,script]
    list2 = [sim_id,N,Niter,N_save_evolution,N_save_distribution,density, integration_type,initial_size_distribution,grain_size_0,alpha_1,alpha_2,alpha_distribution]


    arg_script = str(sim_id) + ' ' + str(N) + ' ' + str(Niter) + ' ' + str(N_save_evolution) + ' ' +str(N_save_distribution) \
     + ' ' +str(density) + ' ' + integration_type  + ' ' \
     + initial_size_distribution + ' ' +str(grain_size_0) + ' '  +str(grain_size_std)  + ' ' \
     +str(pore_size_0) + ' '  +str(pore_size_std)  + ' ' \
     + alpha_distribution+ ' ' + str(alpha_1) + ' ' + str(alpha_2)  

    arg_script_list =[script, str(sim_id), str(N), str(Niter), str(N_save_evolution), str(N_save_distribution), str(density), integration_type, initial_size_distribution, str(grain_size_0),str(grain_size_std),str(pore_size_0),str(pore_size_std), alpha_distribution, str(alpha_1), str(alpha_2)]

    print(arg_script)
    print(program+ " " +script+ " " + arg_script)
    os.system(program+ " " +script+ " " + arg_script)
























