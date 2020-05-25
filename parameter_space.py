from sys import argv
from scipy import fftpack
import numpy as np



"average temperature"
T_av = 263 #K
"average water vapor concentration"
rho_v_av = 1.34 #kg/m^3
"kinetic velocity"
v_kin = 3.3e-3 #m/s 
"conductivity"
k_ice = 2.3 #W/m/K
k_v = 2.4e-2 
k_B = 1.38e-23 #m^2/s^2 kg/K
D_v = 2.0e-5 # m^2/s
d_0 = 9.7e-10 #m


def set_T_av( a ):
	"a is set in K"
	if a > 0:
		T_av = a 
		print("Average temperature set to", T_av ," K")
	
	#"a is given in C"
	else:
		T_av = 273 - a #in Kelvin
		print("Average temperature set to", T_av ," K,", a ," C")

#here we would like to implement the Kelvin equation as function of average temperature
def set_k_v(a):
	k_v = a


