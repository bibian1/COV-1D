# -*- coding: utf-8 -*-
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
import numpy as np
from snow_cells import SnowCell
import parameter_space as ps
import pandas as pd
import csv

class Chain():
	def __init__(self, chain_length = 10 ):

		self.chain_length = chain_length
		self.dt = 0
		self.time = 0


	def initiate_snowcells(self):

		self.snow_cells = []
		for i in self.index_list:
			self.snow_cells.append(\
				SnowCell(index = i,\
					pore_size = self.pore_size_distribution[i],\
					grain_size = self.grain_size_distribution[i],\
					attach_coef = self.alpha_distribution[i],\
					))


	def compute_velocities( self ):

		v_D_arr = self.compute_v_D()

		for i in self.snow_cells:
            #important! velocity is defined by the attachement coefficient from nb 2

			nb1 = (i.index+1)%self.chain_length # correct for grain first
			alpha_i_plus_1 = self.snow_cells[nb1].attach_coef
			v_D_i = v_D_arr[i.index]
			i.update_velocity(alpha_i_plus_1, v_D_i)


	def compute_growth_rates( self ):

		for i in self.snow_cells:
			#important! growthrate is defined by the difference of velocity between the cell itself and nb 1

			nb2 = (i.index-1)%self.chain_length
			v_nb2 = self.snow_cells[nb2].velocity

			i.update_growth_rate( v_nb2 )

	def compute_survival_times( self ):

		for i in self.snow_cells:

			i.update_survival_time()


	"methods that belong to forward integration"

	def integration_size_conserving(self):

		"define the integration time by finding the smallest survival time of negative survival times."
		survival_times = [o.survival_time for o in self.snow_cells]

		"the growing grains have postive survival times and therefore are assigned 'nan', see snow_cells.update_survival_time()"
		self.dt = abs(np.nanmax(survival_times))

		"INTEGRATION OF GRAIN SIZE"

		for i in self.snow_cells:
			i.grain_size = i.grain_size+ i.growth_rate*self.dt


		"define index k"
		k = np.where(survival_times == -self.dt)[0][0]


		"new cell insertion point s"
		s = np.random.randint(0, self.chain_length)

		while s == k:
			s = np.random.randint(0, self.chain_length)


		"add pore size k to index k-1"
		self.snow_cells[(k-1)%self.chain_length].pore_size = self.snow_cells[k].pore_size + self.snow_cells[(k-1)%self.chain_length].pore_size

		"new cell attributes s assigned temporarily to snow cell k"

		# #five random indexes
		# p1,p2,q1,q2,r1 = np.random.randint(0, self.chain_length, size = 5)

		# #sample from present attributes distributions
		# self.snow_cells[k].pore_size =  .5*(self.snow_cells[p1].pore_size+self.snow_cells[p2].pore_size)
		# self.snow_cells[k].grain_size = .5*(self.snow_cells[q1].grain_size+self.snow_cells[q2].grain_size)
		# self.snow_cells[k].attach_coef = self.snow_cells[r1].attach_coef

		# three random indices
		p1,q1,r1 = np.random.randint(0, self.chain_length, size = 3)
		while q1 == k or p1 == k: # dont sample the cell to be deleted
			p1,q1,r1 = np.random.randint(0, self.chain_length, size = 3)

		#sample from present attributes distributions
		self.snow_cells[k].pore_size =  self.snow_cells[p1].pore_size
		self.snow_cells[k].grain_size = self.snow_cells[q1].grain_size
		self.snow_cells[k].attach_coef = self.snow_cells[r1].attach_coef


		self.snow_cells[k].index = s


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

		#time, dt, grain_size, sigma_gs, pore_size, sigma_ps, alpha_av, alpha_std, v, sigma_v

		l_g = np.mean(l_g_j)
		l_p = np.mean(l_p_j)
		v = np.mean(v_j)
		alpha = np.mean(alpha_j)

		l_g_std = np.std(l_g_j)
		l_p_std = np.std(l_p_j)
		v_std = np.std(v_j)
		alpha_std = np.std(alpha_j)

		result_list = [self.time, self.dt, l_g, l_g_std, l_p, l_p_std, alpha, alpha_std, v, v_std]

		with open(path_to_file, "a") as file:
			writer = csv.writer(file)
			writer.writerow([r for r in result_list])


	def initiate_model_size_distributions(self):

		print(self.size_distribution_type)
		print("aimed grain and pore size ", self.lg_av, self.lp_av)

		if self.size_distribution_type == 'uniform':
			self.grain_size_distribution = np.random.uniform(0,2.0*self.lg_av, self.chain_length )
			self.pore_size_distribution = np.random.uniform(0,2.0*self.lp_av, self.chain_length)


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


		if self.size_distribution_type == 'exponential':
			self.grain_size_distribution = np.random.exponential(self.lg_av, self.chain_length )
			self.pore_size_distribution = np.random.exponential(self.lp_av, self.chain_length)

		if self.size_distribution_type == 'gamma':
			self.grain_size_distribution = np.random.gamma(5,1, self.chain_length)*self.lg_av/5
			self.pore_size_distribution = np.random.gamma(5,1, self.chain_length)*self.lp_av/5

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
		M = lil_matrix((4*N, 4*N))
		v = np.zeros(4*N)

		l_g = [o.grain_size for o in self.snow_cells]
		l_p = [o.pore_size for o in self.snow_cells]
		L = np.sum(l_g) + np.sum(l_p)
		phi = np.sum(l_g)/L
		R_mf = (L/(2*N) * (phi/ps.k_i + (1-phi)/ps.k_v)) * self.g
		c = 1/R_mf
		T1 = ps.T_av
		T2 = T1 + ps.G*L

		# Resistors
		def R_1(j):
			if j%2 == 0: # even
				R_1 = (1/2)*(l_g[j//2]/ps.k_i + l_p[j//2]/ps.k_v)
			else: # odd
				R_1 = (1/2)*(l_g[(j+1)//2]/ps.k_i + l_p[(j-1)//2]/ps.k_v)
			return R_1

		def R_2(j):
			if j%2 == 0:
				R_2 = l_g[j//2]/ps.k_i
			else:
				R_2 = l_p[j//2]/ps.k_v
			return R_2

		# Create the matrix M
		for i in range(1, 2*N-1):

			# Define a, b
			a_im1 = 1/R_1(i-1)
			a_i = 1/R_1(i)
			b_i = 1/R_2(i)

			# Insert matrix elements
			M[2*i , 2*i-2] = a_im1
			M[2*i, 2*i] = -a_im1 - a_i - b_i
			M[2*i, 2*i+1] = b_i
			M[2*i, 2*i+2] = a_i
			M[2*i+1, 2*i-1] = c
			M[2*i+1, 2*i] = b_i
			M[2*i+1, 2*i+1] = -2*c-b_i
			M[2*i+1, 2*i+3] = c

		# Boundaries
		for j in [0, 1]:           # T_0^(1) and T_0^(2) = T1
			M[j, :] = 0
			M[j, j] = 1
		v[0], v[1] = T1, T1

		for j in [4*N-2, 4*N-1]:  # T_{2N-1}^(1) and T_{2N-1}^(2) = T2
			M[j, :] = 0
			M[j, j] = 1
		v[4*N-2], v[4*N-1] = T2, T2

		# Solve matrix equation
		T = spsolve(M.tocsr(), v)

		# Local temperatures
		T_top = T[0::2] # temperatures of nodes in the chain

		# Heat fluxes
		q_top  = np.array([(T_top[i+1] - T_top[i]) / R_1(i) for i in range(2*N - 1)])
		TG_pores = q_top[0::2]/ps.k_v

		return TG_pores

	def compute_v_D(self):
		if self.model == 'A':
			l_g = [o.grain_size for o in self.snow_cells]
			l_p = [o.pore_size for o in self.snow_cells]
			phi = np.sum(l_g)/(np.sum(l_g) + np.sum(l_p))
			k_eff = ps.k_v*ps.k_i/(ps.k_v*phi + ps.k_i*(1-phi))
			return np.zeros(self.chain_length) + ps.v_D_prefactor*k_eff/ps.k_v*ps.G

		TG_pores = self.solve_heat_flux()
		return ps.v_D_prefactor * TG_pores


class modelChain(Chain):

	def __init__(self, chain_length = 10):

		Chain.__init__(self, chain_length = chain_length)

	def setParameters(self, grain_size_0 = 1.0e-5 , grain_size_std = 1.0e-6, pore_size_0 = 3.0e-5, pore_size_std = 3.0e-6  ,size_distribution_type = 'lognormal', g = None, model = 'B'):

		self.lg_av = grain_size_0
		self.lg_std = grain_size_std
		self.lp_av = pore_size_0
		self.lp_std = pore_size_std

		self.index_list = np.array([*range(self.chain_length)])
		self.size_distribution_type = size_distribution_type

		self.model = model

		self.initiate_model_size_distributions()

		#default g is g_min, the lower bound of the mean field resistance (thesis eq. 5.7)
		if g is None:
			phi = self.density
			g = ps.k_i*ps.k_v*phi*(1-phi)/(ps.k_v*phi + ps.k_i*(1-phi))**2
		self.g = g


		#set 'fast' kinetics as default.

		self.alpha_distribution_type = 'uniform'
		self.alpha_av = 1.0
		self.alpha_distribution = np.zeros(self.chain_length) + self.alpha_av

		print('kinetics initially set to uniform 1.0')

		# build snowcels
		self.initiate_snowcells()

		# set up the dynamics
		self.compute_velocities()
		self.compute_growth_rates()
		self.compute_survival_times()



	def setKinetics(self, alpha_distribution_type = 'binary', alpha1 = 1, alpha2 = .1):

		self.alpha_distribution_type = alpha_distribution_type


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

			for i in self.snow_cells:
				i.attach_coef = alpha1*abs(np.sin(angles[i.index]))


			self.alpha_av = np.mean([o.attach_coef for o in self.snow_cells])



		self.compute_velocities()
		self.compute_growth_rates()
		self.compute_survival_times()

		print("set Kinetics to ", self.alpha_distribution_type, "with averages ", self.alpha_av)
