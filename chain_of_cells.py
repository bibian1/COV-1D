# -*- coding: utf-8 -*-
from sys import argv
from scipy import fftpack
from scipy.stats import gamma, expon, poisson, lognorm 
import numpy as np
from snow_cells import SnowCell
import parameter_space as ps
from collections import deque
import pandas as pd




class Chain():

	def __init__(self, chain_length = 10, density = .3, grain_size_0 = 1.0e-5  ,size_distribution_type = ['uniform'], alpha_distribution = ['uniform', 1e-1,1e-2]):

		
		self.density = density 
		self.chain_length  = chain_length
		self.lg_av = grain_size_0
		self.lp_av = self.lg_av/self.density
		self.system_size = self.chain_length*self.lg_av + self.chain_length*self.lp_av
		
		
		self.list_of_indices = np.arange(self.chain_length) 
		self.size_distribution_type = size_distribution_type

		self.alpha_distribution_type = alpha_distribution[0]
		
		self.index_list = np.array([*range(chain_length)]) #* unpacks a range object

		self.dt = 0
		self.time = 0

		self.cell_size = self.lg_av+self.lp_av

		#to be depricated

		self.integration_type = 'mass'










		"generating size distrbutions, for now they have the same distribution"


		if self.alpha_distribution_type == 'binary':
			
			alpha_1 = alpha_distribution[1]
			alpha_2 = alpha_distribution[2]
			self.alpha_av = .5*alpha_1+.5*alpha_2

			random_zeros_ones = np.random.randint(0, 2, self.chain_length)
			self.alpha_distribution = alpha_1*random_zeros_ones + alpha_2*(1-random_zeros_ones)
		
		else:
			self.alpha_distribution_type = 'flat'
			self.alpha_av = alpha_distribution[1]

			self.alpha_distribution = np.zeros(self.chain_length) + self.alpha_av


		# self.system_size = system_size
		print(self.size_distribution_type)

		self.initiate_size_distribution()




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
		
		"initiate snow cells neighbors "

		neighbor_1 = (self.index_list+1)%self.chain_length
		neighbor_2 = (self.index_list-1)%self.chain_length
		neighbor_3 = (self.index_list-2)%self.chain_length

		self.neighbors = []

		for i in self.index_list:
			self.neighbors.append([neighbor_1[i],neighbor_2[i],neighbor_3[i]])

		"initiate snow cells neighbors "

		self.snow_cells = []
		for i in self.index_list:
			self.snow_cells.append(\
				SnowCell(index = i, cell_position = self.cell_positions[i],\
					pore_size = self.pore_size_distribution[i],\
					grain_size = self.grain_size_distribution[i],\
					attach_coef = self.alpha_distribution[i],\
					neighbors = self.neighbors[i],\
					))


		self.compute_velocities()
		self.compute_growth_rates()
		self.compute_survival_times()

		self.system_size = sum([o.grain_size for o in self.snow_cells])+sum([o.pore_size for o in self.snow_cells])




	"methods that belong to the initiation, but can be used for testing too"

	def some_random_function(self):
		print("I don't get it i'm stupid")	

	def compute_velocities( self ):

		for i in self.snow_cells:
            #important! velocity is defined by the attachement coefficient from nb 2
			nb2 = i.neighbors[1]
			alpha_i_min_1 = self.snow_cells[nb2].attach_coef
			i.update_velocity( alpha_i_min_1 )


	def compute_growth_rates( self ):

		for i in self.snow_cells:
			#important! growthrate is defined by the difference of velocity between the cell itself and nb 1
			nb1 = i.neighbors[2]
			v_nb1 = self.snow_cells[nb1].velocity

			i.update_growth_rate( v_nb1 )

	def compute_survival_times( self ):

		for i in self.snow_cells:

			i.update_survival_time()

	def update_cell_position( self ):

		position_cells = []


		for i in self.snow_cells:

			
			i.pore_position = i.cell_position + i.pore_size/2
			i.grain_position = i.cell_position + i.pore_size + i.grain_size/2



			position_cells.append(i.cell_position)

		#update chain attribute 
		self.cell_positions = position_cells




	"methods that belong to forward integration"

	# def integration( self ):



	# 	"Step:0 find the smallest survival time"

	# 	survival_times = [o.survival_time for o in self.snow_cells]
		
	# 	dt = abs(np.nanmax(survival_times))

	# 	self.dt = dt

	# 	indices_of_death = np.where(survival_times == -dt)[0]

	# 	# print("Number of deaths",len(indices_of_death),", Indices = ", indices_of_death ," dt = ", dt)

	# 	"Step:1 integration over time dt = smallest survival time"

	# 	for i in self.snow_cells:

	# 		# print("test", i.index)
	# 		# position moves forward in time modulus the total lenght of the chain, 
	# 		i.cell_position = (i.cell_position + i.velocity*dt)%self.total_size
	# 		# grainsizes grow or schrink with the growth rate. The choice of dt ensures death for that grain
	# 		i.grain_size = i.grain_size + i.growth_rate*dt



		
	# 	"Step:2 For each grain that shrinks to zero length, merging, and reindexing for all indices above k, deletion of cell k+1"

	# 	#if we have more then one cell to kill, the idex of death must decreased as well
	# 	counter = 0

	# 	for k in indices_of_death:


	# 		#if more than 1 cell is killed at one integration step, the index of the next cell to be 
	# 		#killed is decremented by the number of cells already killed.
	# 		k_actual = k - counter

			

	# 		"Step 2.I a : non-trivial: Increase pore size k with neighboring pore k+1"
			
	# 		self.snow_cells[k_actual].pore_size = self.snow_cells[k_actual].pore_size \
	# 		+ self.snow_cells[(k_actual+1)%self.chain_length].pore_size 

			
			
	# 		"Step 2.I b : non-trivial: Increase average position of pore k with half of th pore size k+1  "
	# 		# self.snow_cells[k_actual].cell_position = \
	# 		# (self.snow_cells[k_actual].cell_position + self.snow_cells[(k_actual+1)%self.chain_length].pore_size/2.0)%self.total_size


	# 		"Step 2.I c : Inherit grain attributes from grain k+1 "

	# 		self.snow_cells[k_actual].grain_size = self.snow_cells[(k_actual+1)%self.chain_length].grain_size
	# 		self.snow_cells[k_actual].attach_coef = self.snow_cells[(k_actual+1)%self.chain_length].attach_coef 



	# 		"Step 2.II : Kill snow-cell k+1  "
			

	# 		#================================killing====================================

	# 		del self.snow_cells[(k_actual+1)%self.chain_length]

	# 		"step 2.III  : decrement all indices above k + 1 from i to i - 1" #why i-1? 

	# 		for i in range((k_actual + 1)%self.chain_length, self.chain_length - 1):
	# 			# print("before", i, self.snow_cells[i].index)

	# 			self.snow_cells[i].index = (self.snow_cells[i].index -1)%self.chain_length



	# 		self.chain_length = self.chain_length -1
				

	# 		self.list_of_indices = np.arange(self.chain_length) 
	# 		self.update_cell_position()

	# 		"step 2.IV : assign new neighbors" #why i-1? 

	# 		for i in self.snow_cells :
	# 			j = i.index 
	# 			i.neighbors = [(j+1)%self.chain_length,(j-1)%self.chain_length,(j-2)%self.chain_length]


	# 		"step 2.V : Update velocity, growth rate, and survival time of k "

	# 		for i in self.snow_cells :


	# 			if i.index == (k_actual-1)%self.chain_length or (k_actual)%self.chain_length or (k_actual-1)%self.chain_length:
	# 				nb2_i = int(i.neighbors[1])

	# 				v2 = self.snow_cells[nb2_i].attach_coef
	# 				i.update_velocity(v2)

	# 				nb1_i = int(i.neighbors[0])
	# 				v1 = self.snow_cells[nb1_i].velocity

	# 				i.update_growth_rate(v1)

	# 				i.update_survival_time()

	# 			i.update_survival_time()


	# 		counter = counter + 1

	# 	if self.integration_type == 'N':

	# 		"to be adjusted: random insertion position "

	# 		new_chain_length = self.chain_length + 1

	# 		#max index

	# 		n = self.chain_length-1
	# 		"insert a random grain and pore size at the end of the chain, chosen from the existing distribution"
	# 		p1 = np.random.randint(0, self.chain_length)	
	# 		p2 = np.random.randint(0, self.chain_length)	
	# 		q1 = np.random.randint(0, self.chain_length)
	# 		q2 = np.random.randint(0, self.chain_length)
	# 		r = np.random.randint(0, self.chain_length)

			

	# 		pore_size_p = .5*(self.snow_cells[p1].pore_size+self.snow_cells[p2].pore_size)
	# 		grain_size_q = .5*(self.snow_cells[q1].grain_size+self.snow_cells[q2].grain_size)
	# 		attach_coef_r = self.snow_cells[r].attach_coef


	# 		cell_size_N = pore_size_p + grain_size_q

	# 		self.cell_positions.append(self.cell_positions[n] + self.snow_cells[ n ].grain_size + self.snow_cells[ n ].pore_size )
	# 		self.pore_positions.append(self.cell_positions[n+1] + pore_size_p/2)
	# 		self.grain_positions.append(self.cell_positions[n+1] + pore_size_p + grain_size_q/2 )



			


	# 		self.list_of_indices = np.append(self.list_of_indices, int(n+1))


	# 		# #adjust when random insertion is chosen to modulus chain 

	# 		neighbors_N = [ 0 , n , n-1]


	# 		self.pore_size_distribution = np.append(self.pore_size_distribution,pore_size_p)
	# 		self.grain_size_distribution = np.append(self.grain_size_distribution,grain_size_q)
	# 		self.alpha_distribution = np.append(self.alpha_distribution,attach_coef_r)
	# 		self.neighbors = np.append(self.neighbors,neighbors_N)
			


			
	# 		"new index for cell n+1"
	# 		N = n+1

	# 		np.append(self.list_of_indices, N)

	# 		self.snow_cells.append(\
	# 			SnowCell(index = self.list_of_indices[N] , cell_position = self.cell_positions[N-1],\
	# 				pore_size = pore_size_p,\
	# 				grain_size = grain_size_q,\
	# 				attach_coef = attach_coef_r ,\
	# 				neighbors = neighbors_N ,\
	# 				))

	# 		self.chain_length = self.chain_length+1

	# 		"adjust new neighbors of neighbors"

	# 		for i in self.snow_cells :
	# 			j = i.index 
	# 			i.neighbors = [(j+1)%self.chain_length,(j-1)%self.chain_length,(j-2)%self.chain_length]



	# 		for i in self.snow_cells :
				

	# 			if i.index == (N-1)%self.chain_length or (N)%self.chain_length or (N+1)%self.chain_length:
	# 				# print(i.neighbors[1])
	# 				nb2_i = int(i.neighbors[1])

	# 				v2 = self.snow_cells[nb2_i].attach_coef
	# 				i.update_velocity(v2)

	# 				nb1_i = int(i.neighbors[0])
	# 				v1 = self.snow_cells[nb1_i].velocity

	# 				i.update_growth_rate(v1)

	# 			i.update_survival_time()	

			

	# 	return dt

	def integration_size_conserving(self):
		"important: redundency is not build in"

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
		s = np.random.randint(0, self.chain_length)

		while s == k:
			s = np.random.randint(0, self.chain_length)
				

		"add pore size k to index k+1"
		self.snow_cells[(k+1)%self.chain_length].pore_size = self.snow_cells[k].pore_size + self.snow_cells[(k+1)%self.chain_length].pore_size 



		"new cell attributes k"

		#five random indexes
		p1,p2,q1,q2,r = np.random.randint(0, self.chain_length, size = 5)	
		
		#sample from present attributes distributions
		self.snow_cells[k].pore_size =  .5*(self.snow_cells[p1].pore_size+self.snow_cells[p2].pore_size)
		self.snow_cells[k].grain_size = .5*(self.snow_cells[q1].grain_size+self.snow_cells[q2].grain_size)
		self.snow_cells[k].attach_coef = self.snow_cells[r].attach_coef
		
		

		self.snow_cells[k].index = s

		"set snowcell k attributes to s"


		self.snow_cells.insert(s, self.snow_cells[k])


		"shift all indexes between k and s -1, and delete snowcell k "
		if k <= s:

			for i in range(k+1 , s+1 ):
				self.snow_cells[i].index = self.snow_cells[i].index - 1 

			
			self.snow_cells.pop(k)

		"shift all indexes between k and s +1, and delete snowcell k+1 "


		if s < k:
			for i in range(s+1, k+1):
				self.snow_cells[i].index = self.snow_cells[i].index + 1 

			
			self.snow_cells.pop(k+1)

		"identify new neighbors"


		for i in self.snow_cells:
			j = i.index
			i.neighbors = [(j+1)%self.chain_length,(j-1)%self.chain_length,(j-2)%self.chain_length]

		for i in self.snow_cells :
			

			if i.index == (k-1)%self.chain_length or (k)%self.chain_length or (k+1)%self.chain_length:

				nb2_i = int(i.neighbors[1])

				v2 = self.snow_cells[nb2_i].attach_coef
				i.update_velocity(v2)

				nb1_i = int(i.neighbors[0])
				v1 = self.snow_cells[nb1_i].velocity

				i.update_growth_rate(v1)

			if i.index == (s-1)%self.chain_length or (s)%self.chain_length or (s+1)%self.chain_length:

				nb2_i = int(i.neighbors[1])

				v2 = self.snow_cells[nb2_i].attach_coef
				i.update_velocity(v2)

				nb1_i = int(i.neighbors[0])
				v1 = self.snow_cells[nb1_i].velocity

				i.update_growth_rate(v1)

			i.update_survival_time()

		self.time = self.time+self.dt


	def integration_mass_conserving(self):
		"important: redundency is not build in"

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


		for i in self.snow_cells:
			j = i.index
			i.neighbors = [(j+1)%self.chain_length,(j-1)%self.chain_length,(j-2)%self.chain_length]

		for i in self.snow_cells :
			

			if i.index == (k-1)%self.chain_length or (k)%self.chain_length or (k+1)%self.chain_length:

				nb2_i = int(i.neighbors[1])

				v2 = self.snow_cells[nb2_i].attach_coef
				i.update_velocity(v2)

				nb1_i = int(i.neighbors[0])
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


	def save_evolution_data(self, iteration , path_to_file_meta_data, path_to_file ):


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



	def initiate_size_distribution(self):

		print(self.size_distribution_type)

		if self.size_distribution_type == 'uniform':
			self.grain_size_distribution = np.random.uniform(0,2.0*self.lg_av, self.chain_length )
			self.pore_size_distribution = np.random.uniform(0,2.0*self.lp_av, self.chain_length)
			self.system_size = np.sum(self.grain_size_distribution)+np.sum(self.pore_size_distribution)


		if self.size_distribution_type == 'lognormal':
			#insert as new variable if initial variance should be tuned
			meanx_g = self.lg_av
			var_g = .25*self.lg_av**2

			mu_g = np.log(meanx_g**2/np.sqrt(var_g+meanx_g**2))
			sigma_g = np.log(1+var_g/meanx_g**2)


			self.grain_size_distribution = np.random.lognormal(mu_g, sigma_g , self.chain_length )

			meanx_p = self.lp_av
			var_p = .25*self.lp_av**2

			mu_p = np.log(meanx_p**2/np.sqrt(var_p+meanx_p**2))
			sigma_p = np.log(1+var_p/meanx_p**2)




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
		self.lp_av = np.mean(self.pore_size_distribution)




		print(self.system_size, self.lg_av, self.lp_av)















	def __del__(self):

		""" DESTRUCKTOR!!! """
		pass





