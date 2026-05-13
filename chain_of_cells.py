# -*- coding: utf-8 -*-
from sys import argv
from scipy import fftpack
from scipy.stats import gamma, expon, poisson, lognorm 
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
import numpy as np
from snow_cells import SnowCell
import parameter_space as ps
from collections import deque
import pandas as pd
import csv

class Chain():
	def __init__(self, chain_length = 10 ):

		self.chain_length = chain_length
		self.dt = 0
		self.time = 0
		self.integration_type = 'mass'


	"methods that belong to the initiation, but can be used for testing too"

	def some_random_function(self):
		print("I don't get it i'm stupid")	

	def initiate_snowcells(self):

		"initiate snowcell positions "
		position_x0 = [0]
		position_x1 = [.5*self.pore_size_distribution[0]]
		position_x2 = [self.pore_size_distribution[0]+.5*self.grain_size_distribution[0]]

		for i in self.index_list[1:]:
			cell_size = self.pore_size_distribution[i-1]+self.grain_size_distribution[i-1]
			position_x0.append(position_x0[i-1] + cell_size)
			position_x1.append(position_x0[i-1] + cell_size + .5*self.pore_size_distribution[i])
			position_x2.append(position_x0[i-1] + cell_size + self.pore_size_distribution[i]+.5*self.grain_size_distribution[i])
		
		self.cell_positions = position_x0
		self.pore_positions = position_x1
		self.grain_positions = position_x2

		self.total_size = sum(self.pore_size_distribution)+sum(self.grain_size_distribution)
		
		# "initiate snow cells neighbors "

		# neighbor_1 = (self.index_list+1)%self.chain_length
		# neighbor_2 = (self.index_list-1)%self.chain_length
		# neighbor_3 = (self.index_list-2)%self.chain_length

		# self.neighbors = []

		# for i in self.index_list:
		# 	self.neighbors.append([neighbor_1[i],neighbor_2[i],neighbor_3[i]])

		"initiate snow cells neighbors "

		self.snow_cells = []
		for i in self.index_list:
			self.snow_cells.append(\
				SnowCell(index = i, cell_position = self.cell_positions[i],\
					pore_size = self.pore_size_distribution[i],\
					grain_size = self.grain_size_distribution[i],\
					attach_coef = self.alpha_distribution[i],\
					))



	def compute_velocities( self ):
		
		v_D_arr = self.compute_v_D()

		for i in self.snow_cells:
            #important! velocity is defined by the attachement coefficient from nb 2
			# nb2 = i.neighbors[1]
			# nb1 = (i.index+1)%self.chain_length 
			nb1 = (i.index-1)%self.chain_length 
			alpha_i_plus_1 = self.snow_cells[nb1].attach_coef
			v_D_i = v_D_arr[i.index]
			i.update_velocity(alpha_i_plus_1, v_D_i)


	def compute_growth_rates( self ):
		#ui = vi+1 - vi?
		for i in self.snow_cells:
			#important! growthrate is defined by the difference of velocity between the cell itself and nb 1
			# nb1 = i.neighbors[2]
			# nb2 = (i.index-1)%self.chain_length 
			nb2 = (i.index+1)%self.chain_length 
			v_nb2 = self.snow_cells[nb2].velocity

			i.update_growth_rate( v_nb2 )

	def compute_survival_times( self ):

		for i in self.snow_cells:

			i.update_survival_time()

	"cell position should be depricated"
	def update_cell_position( self ):

		position_cells = []


		for i in self.snow_cells:

			
			i.pore_position = i.cell_position + i.pore_size/2
			i.grain_position = i.cell_position + i.pore_size + i.grain_size/2



			position_cells.append(i.cell_position)

		#update chain attribute 
		self.cell_positions = position_cells


	"methods that belong to forward integration"

	def integration_size_conserving(self):
		"important: redundency is not build in"



		"define the integration time by finding the smallest survival time of negative survival times."
		survival_times = [o.survival_time for o in self.snow_cells]

		"the growing grains have postive survival times and therefore are assigned 'nan', see snow_cells.update_survival_time()"
		self.dt = abs(np.nanmax(survival_times))

		# print(self.dt)
		"INTEGRATION OF GRAIN SIZE"

		for i in self.snow_cells:
			i.grain_size = i.grain_size+ i.growth_rate*self.dt



		"define index k"
		k = np.where(survival_times == -self.dt)[0][0]

		# print("kill cell", k ,"size ",self.snow_cells[k].growth_rate*self.dt,"rate", self.snow_cells[k].growth_rate,self.snow_cells[k].survival_time)



		"new cell insertion point s"
		s = np.random.randint(0, self.chain_length)

		while s == k:
			s = np.random.randint(0, self.chain_length)


		# print(k,s)
		# for i in self.snow_cells :
		# 	print(i.index, i.grain_size, i.growth_rate, i.survival_time)
				

		"add pore size k to index k-1"
		self.snow_cells[(k-1)%self.chain_length].pore_size = self.snow_cells[k].pore_size + self.snow_cells[(k-1)%self.chain_length].pore_size 




		"new cell attributes s assigned temporarily to snow cell k"

		#five random indexes
		p1,p2,q1,q2,r1,r2 = np.random.randint(0, self.chain_length, size = 6)	
		
		#sample from present attributes distributions
		self.snow_cells[k].pore_size =  .5*(self.snow_cells[p1].pore_size+self.snow_cells[p2].pore_size)
		self.snow_cells[k].grain_size = .5*(self.snow_cells[q1].grain_size+self.snow_cells[q2].grain_size)
		self.snow_cells[k].attach_coef = self.snow_cells[r1].attach_coef 
		

		self.snow_cells[k].index = s


		"set snowcell k attributes to s"


		# self.snow_cells.insert(s, self.snow_cells[k])


		"shift all indexes between k and s -1, and delete snowcell k "
		if k < s:
			self.snow_cells.insert(s, self.snow_cells[k])

			for i in range(k+1 , s+1 ):
				self.snow_cells[i].index = self.snow_cells[i].index - 1 

			
			self.snow_cells.pop(k)

		"shift all indexes between k and s +1, and delete snowcell k+1 "


		if s < k:
			self.snow_cells.insert(s, self.snow_cells[k])
			for i in range(s+1, k+1):
				self.snow_cells[i].index = self.snow_cells[i].index + 1 

			
			self.snow_cells.pop(k+1)

		"recompute ALL velocities (since the temperature field changes)"
		self.compute_velocities()
		self.compute_growth_rates()
		self.compute_survival_times()

		# OLD: Recompute velocities for modified cells
		# list_indices = set(np.array([k-1,k,k+1,s-1,s,s+1]))
		
		# for i in self.snow_cells :

		# 	if i.index in list_indices:
		# 		nb1 = (i.index+1)%self.chain_length
		# 		a1 = self.snow_cells[nb1].attach_coef
		# 		i.update_velocity(a1, )

		# for i in self.snow_cells:

		# 	if i.index in list_indices:
		# 		nb2 = (i.index-1)%self.chain_length
		# 		vmin = self.snow_cells[nb2].velocity
		# 		i.update_growth_rate(vmin)

		# for i in self.snow_cells:
		# 	i.update_survival_time()




		self.time = self.time+self.dt






	def integration_mass_conserving(self):
		"depracated!!! important: redundency is not build in"

		"define the integration time by finding the smallest survival time of negative survival times."
		survival_times = [o.survival_time for o in self.snow_cells]

		"the growing grains have postive survival times and therefore are assigned 'nan', see snow_cells.update_survival_time()"
		self.dt = abs(np.nanmax(survival_times))


		"INTEGRATION OF GRAIN SIZE"

		for i in self.snow_cells:
			i.grain_size = i.grain_size+ i.growth_rate*self.dt



		"define index k"
		k = np.where(survival_times == -self.dt)[0][0]
		"new cell insertion point"

				

		"add pore size k to index k+1"
		self.snow_cells[(k+1)%self.chain_length].pore_size = self.snow_cells[k].pore_size + self.snow_cells[(k+1)%self.chain_length].pore_size 


		"shift all indexes between k and N, and delete snowcell k "

		for i in range((k+1)%self.chain_length , self.chain_length ):
			self.snow_cells[i].index = self.snow_cells[i].index - 1 

			
		self.snow_cells.pop(k)

		self.chain_length = len(self.snow_cells)
		

		"identify new neighbors"


		# for i in self.snow_cells:
		# 	j = i.index
		# 	i.neighbors = [(j+1)%self.chain_length,(j-1)%self.chain_length,(j-2)%self.chain_length]

		for i in self.snow_cells :
			

			if i.index == (k-1)%self.chain_length or (k)%self.chain_length or (k+1)%self.chain_length:

				# nb2_i = int(i.neighbors[1])
				nb2_i = (i.index-1)%self.chain_length



				v2 = self.snow_cells[nb2_i].attach_coef
				i.update_velocity(v2)

				# nb1_i = int(i.neighbors[0])
				nb1_i = (i.index+1)%self.chain_length

				v1 = self.snow_cells[nb1_i].velocity

				i.update_growth_rate(v1)

			i.update_survival_time()

		self.time = self.time+self.dt


	def save_chain_attributes(self, iteration , path_to_file ):


		file_name =path_to_file + "_att_snow_cell_%s_N_%s-iter_%s.csv"%(self.size_distribution_type, self.chain_length, iteration )


		with open(file_name, "w") as f:
			f.write("# metadata, size distribution type: " + str(self.size_distribution_type) + ", alpha_distribution type: " + str(self.alpha_distribution_type) +"\n"  )

		v =[o.velocity for o in self.snow_cells]  
		l_g = [o.grain_size for o in self.snow_cells]  
		l_p = [o.pore_size for o in self.snow_cells] 
		alpha = [o.attach_coef for o in self.snow_cells] 
		u = [o.growth_rate for o in self.snow_cells] 

		df = pd.DataFrame({"grain_size": l_g , "pore_size": l_p, "alpha": alpha, "growth_rate": u, "velocity": v} )
		df.to_csv(file_name, mode = 'a' ) 


	def save_evolution_data(self, path_to_file ):


		l_g_j = [o.grain_size for o in self.snow_cells] 
		l_p_j = [o.pore_size for o in self.snow_cells] 
		v_j = [o.velocity for o in self.snow_cells] 
		alpha_j = [o.attach_coef for o in self.snow_cells] 

		#time, grain_size, pore_size, sigma_gs, sigma_ps, alpha_av, alpha_std, v, sigma_v

		l_g = np.mean(l_g_j)
		l_p = np.mean(l_p_j)
		v = np.mean(v_j)
		alpha = np.mean(alpha_j)

		l_g_std = np.std(l_g_j)
		l_p_std = np.std(l_p_j)
		v_std = np.std(v_j)
		alpha_std = np.std(alpha_j)

		result_list = [self.time, self.dt, l_g, l_g_std, l_p, l_p_std, alpha, alpha_std, v, v_std]
		#print(result_list)

		with open(path_to_file, "a") as file:
			writer = csv.writer(file)
			writer.writerow([r for r in result_list])


	def initiate_model_size_distributions(self):

		print(self.size_distribution_type)
		print("aimed grain and pore size ", self.lg_av, self.lp_av)

		if self.size_distribution_type == 'uniform':
			self.grain_size_distribution = np.random.uniform(0,2.0*self.lg_av, self.chain_length )
			self.pore_size_distribution = np.random.uniform(0,2.0*self.lp_av, self.chain_length)
			self.system_size = np.sum(self.grain_size_distribution)+np.sum(self.pore_size_distribution)


		if self.size_distribution_type == 'lognormal':
			#insert as new variable if initial variance should be tuned
			meanx_g = self.lg_av
			var_g = self.lg_std**2

			mu_g = np.log(meanx_g**2/np.sqrt(var_g+meanx_g**2))
			sigma_g = np.sqrt(np.log(1+var_g/meanx_g**2))


			self.grain_size_distribution = np.random.lognormal(mu_g, sigma_g , self.chain_length )

			meanx_p = self.lp_av
			var_p = self.lp_std**2

			mu_p = np.log(meanx_p**2/np.sqrt(var_p+meanx_p**2))
			sigma_p = np.sqrt(np.log(1+var_p/meanx_p**2))


			self.pore_size_distribution = np.random.lognormal(mu_p, sigma_p, self.chain_length)
			self.system_size = np.sum(self.grain_size_distribution)+np.sum(self.pore_size_distribution)


		if self.size_distribution_type == 'exponential':
			self.grain_size_distribution = np.random.exponential(self.lg_av, self.chain_length )
			self.pore_size_distribution = np.random.exponential(self.lp_av, self.chain_length)
			self.system_size = np.sum(self.grain_size_distribution)+np.sum(self.pore_size_distribution)

		if self.size_distribution_type == 'gamma':
			self.grain_size_distribution = np.random.gamma(5,1, self.chain_length)*self.lg_av/5
			self.pore_size_distribution = np.random.gamma(5,1, self.chain_length)*self.lp_av/5
			self.system_size = np.sum(self.grain_size_distribution)+np.sum(self.pore_size_distribution)

		#not working yet

		if self.size_distribution_type == 'poisson':
			print("be aware of the snake")
			self.grain_size_distribution = np.random.poisson(self.lg_av, self.chain_length)
			self.pore_size_distribution = np.random.poisson(self.lp_av,self.chain_length)
			self.system_size = np.sum(self.grain_size_distribution)+np.sum(self.pore_size_distribution)

		self.lg_av = np.mean(self.grain_size_distribution)
		self.lg_std = np.std(self.grain_size_distribution)
		self.lp_av = np.mean(self.pore_size_distribution)
		self.lp_std = np.std(self.pore_size_distribution)
		self.density = self.lg_av/(self.lg_av+self.lp_av) 

		print("chain initialized with density ", self.density, "and system_size ", self.system_size )
		print("grain size", self.lg_av, self.lg_std)
		print("pore size", self.lp_av, self.lp_std)


	def solve_heat_flux(self):
		N = self.chain_length
		M = lil_matrix((2*N, 2*N))
		v = np.zeros(2*N)

		l_g_j = [o.grain_size for o in self.snow_cells] 
		l_p_j = [o.pore_size for o in self.snow_cells]
		l_g = np.mean(l_g_j)
		l_p = np.mean(l_p_j)

		grad = (ps.k_i - ps.k_v)*ps.G
		a_av = ps.k_i/l_g
		b_av = ps.k_v/l_p

		# Setting R_mf = inf does not recover original result but has t^-1/2
		# a_av = 1e-11
		# b_av = 1e-12

		# Create the matrix M and vector v
		for i in range(N):

			# Periodic BC
			im1 = (i-1)%N
			tim2 = (2*i-2)%(2*N)
			tim1 = (2*i-1)%(2*N)
			tip1 = (2*i+1)%(2*N)
			

			# Define a, b
			a_i = ps.k_i/l_g_j[i] 
			b_i = ps.k_v/l_p_j[i]
			a_im1 = ps.k_i/l_g_j[im1] #shifted for pore first indexing

			# Insert matrix elements. 0-indexing, not 1-indexing as in thesis.
			# eta_i^g has index 2i, eta_i^p has index 2i + 1
			M[2*i, tim2] = a_av - a_im1 - b_i
			M[2*i , tim1] = a_im1
			M[2*i, tip1] = b_i
			M[tip1, tim2] = b_i
			M[tip1, 2*i] = a_i
			M[tip1, tip1] = b_av - a_i - b_i
			

			# Insert vector element
			v[2*i] = grad
			v[tip1] = -grad
		
		# Solve matrix equation
		eta = spsolve(M.tocsr(), v)

		return eta
	
	def compute_v_D(self):
		self.temperature_fluctuations = self.solve_heat_flux()
		#print(self.temperature_fluctuations[0:3])
		v_D_arr = np.zeros(self.chain_length)

		for i in range(self.chain_length):
			v_D_arr[i] = ps.v_D_prefactor * ((self.temperature_fluctuations[(2*i+1)%(2*self.chain_length)] - self.temperature_fluctuations[(2*i-2)%(2*self.chain_length)])/self.snow_cells[i].pore_size + ps.G)
		
		return v_D_arr

	def __del__(self):

		""" DESTRUCKTOR!!! """
		pass

class modelChain(Chain):

	def __init__(self, chain_length = 10):

		self.chain_length  = chain_length

		Chain.__init__(self, chain_length = 10)

		self.chain_length  = chain_length

	def setParameters(self, grain_size_0 = 1.0e-5 , grain_size_std = 1.0e-6, pore_size_0 = 3.0e-5, pore_size_std = 3.0e-6  ,size_distribution_type = ['lognormal']):

		self.lg_av = grain_size_0
		self.lg_std = grain_size_std
		self.lp_av = pore_size_0
		self.lp_std = pore_size_std
		self.density = self.lg_av/(self.lg_av+self.lp_av) #maybe change to icedensity

		self.list_of_indices = np.arange(self.chain_length)
		self.cell_size = self.lg_av+self.lp_av 
		self.system_size = self.chain_length*self.lg_av + self.chain_length*self.lp_av

		self.index_list = np.array([*range(self.chain_length)]) 
		self.size_distribution_type = size_distribution_type

		self.initiate_model_size_distributions()


		#set 'fast' kinetics as default. 

		self.alpha_distribution_type = 'uniform'
		self.alpha_av = 1.0
		self.alpha_distribution = np.zeros(self.chain_length) + self.alpha_av

		print('kinetics initially set to uniform 1.0')

		# build snowcels
		self.initiate_snowcells()
		self.system_size = sum([o.grain_size for o in self.snow_cells])+sum([o.pore_size for o in self.snow_cells])
		
		# set up the dynamics
		self.compute_velocities()
		self.compute_growth_rates()
		self.compute_survival_times()

		#set integration type "mass" to default. 
		self.integration_type = 'mass'



	def setKinetics(self, alpha_distribution_type = 'binary', alpha1 = 1, alpha2 = .1):	

		self.alpha_distribution_type = alpha_distribution_type
		

		"generating size distrbutions, for now they have the same distribution"



		if self.alpha_distribution_type == 'binary':

			self.alpha_av = .5*alpha1+.5*alpha2

		
			random_zeros_ones = np.random.randint(0, 2, self.chain_length)
			for i in self.snow_cells:
				i.attach_coef = alpha1*random_zeros_ones[i.index] + alpha2*(1-random_zeros_ones[i.index])

		if self.alpha_distribution_type == 'uniform':

			self.alpha_av = alpha1
			for i in self.snow_cells:
				i.attach_coef = alpha1

		if self.alpha_distribution_type == 'orientation':

			angles = np.random.uniform(0,2.0*np.pi, self.chain_length)

			self.alpha_av = alpha1
			for i in self.snow_cells:
				i.attach_coef = alpha1*abs(np.sin(angles[i.index]))


			self.alpha_av = np.mean([o.attach_coef for o in self.snow_cells])
			



		self.compute_velocities()
		self.compute_growth_rates()
		self.compute_survival_times()

		print("set Kinetics to ", self.alpha_distribution_type, "with averages ", self.alpha_av)




	def __del__(self):

		""" DESTRUCKTOR!!! """
		pass


