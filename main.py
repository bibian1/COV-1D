from sys import argv
from scipy import fftpack
import numpy as np
import matplotlib.pyplot as plt



from chain_of_cells import Chain
from snow_cells import SnowCell

# plt.close("all")

# alpha_distribution = "binary"
alpha_1 = 1e-1
alpha_2 = 1e-2
alpha_distribution = ['binary',alpha_1,alpha_2]

# alpha = 1e-2
# alpha_distribution = ['flat', alpha ]
cell_size = 1e-5
size_distribution = ['uniform',cell_size]
# size_distribution = 'flat'

N =1500
density = .4

my_first_chain = Chain(N, density, size_distribution , alpha_distribution)


my_first_chain.some_random_function()

list_snowcells = my_first_chain.snow_cells
my_first_chain.compute_velocities()
my_first_chain.compute_growth_rates()
my_first_chain.compute_survival_times()




# my_first_chain.compute_growth_rates()
# for i in list_snowcells:
# 	print(i.grain_size)

# 	v2 = list_snowcells[nb2_i].velocity
# 	i.update_velocity(v2)

# 	nb1_i = int(i.neighbors[0])
# 	v1 = list_snowcells[nb1_i].velocity

# 	i.update_growth_rate(v1)

# 	i.update_survival_time()



print("before integration")

# for i in list_snowcells:
	# print(i.index, i.grain_size ,"alpha = ", i.attach_coef,"v = " ,i.velocity, "u = ", i.growth_rate, "tau = ",i.survival_time)



dt = [0]

L = my_first_chain.total_size
l0 = L/N*density
average_size = [l0]
s0 =N/L/density

s_k = [s0]

time_t = [0]
t_k = 0
for k in range(1400):

	dt_k = my_first_chain.integration()
	t_k = t_k + dt_k
	time_t.append(t_k)

	l_p = list_snowcells[:]



	l_k = L/my_first_chain.chain_length*density
	s_k.append(my_first_chain.chain_length/L/density)

	average_size.append(l_k)
	
	# print(t_k, l_k, len(time_t),len(average_size))

# plt.figure()

plt.plot(time_t, s_k/s0 , '-', marker = '.', label=r'\overline{\alpha}=%s'%str(my_first_chain.alpha_av))


plt.show()