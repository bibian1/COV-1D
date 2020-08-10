from sys import argv
from scipy import fftpack
import numpy as np



N = 300 
Niter = 1600 

N_save_evolution = 10 
N_save_distribution = 500 

density = .3 
integration_type = 'N'

initial_size_distribution = 'lognormal' 
grain_size_0 = 1e-5



alpha_1 = 1
alpha_2 = .01
alpha_distribution = 'binary'