# -*- coding: utf-8 -*-
from sys import argv
from scipy import fftpack
import numpy as np
import parameter_space as ps

np.seterr(divide='ignore')

"This class generates a chain segment, called a snow cell consisting of a pore and a consequetive "
class SnowCell():

	def __init__(self, \
		index = 0, cell_position = 0.0, \
		pore_size = .5, grain_size = .5, \
		attach_coef = 1e-1 ,neighbors = [0,0,0] ,\
		velocity = 0, growth_rate = 1e-10, \
		survival_time = 1e10):

		self.index = index
		self.cell_position = cell_position

		
		self.pore_size = pore_size
		self.grain_size = grain_size
		self.grain_position = self.cell_position + .5*self.grain_size
		self.attach_coef = attach_coef
		self.neighbors = neighbors
		#self.velocity = velocity
		self.vleft = velocity
		self.vright = velocity
		self.growth_rate = growth_rate 	
		self.survival_time = survival_time

	"update velocity due to change in poresize and attachment coef. due to annihilation of a neighboring grain."
	def update_velocity( self, attach_coef_nb1, v_D_left, v_D_right ):


		factor = ps.D_v/ps.v_kin*(self.attach_coef + float(attach_coef_nb1))/(self.attach_coef*float(attach_coef_nb1))/self.pore_size
		self.vleft = v_D_left
		self.vright = v_D_right
		# self.vleft = v_D_left/(1+factor)
		# self.vright = v_D_right/(1+factor)
		

	"Update growth rate, due to change in velocity of this cell, or the first neighbor"
	def update_growth_rate(self, velocity_nb2):


		self.growth_rate = self.vright -velocity_nb2 # correct for grain-first index convention

	"Update survival_time due to changing grain size."
	def update_survival_time(self):
		if self.growth_rate >=	 0:
			self.survival_time = float('nan')
		else:
			self.survival_time = self.grain_size/self.growth_rate


	def __del__(self):
		""" DESTRUCKTOR!!! """
		pass







