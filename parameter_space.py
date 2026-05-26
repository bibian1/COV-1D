from sys import argv
from scipy import fftpack
import numpy as np



"average temperature"
T_av = 263 #K
"average water vapor concentration"
rho_v_av = 2e-3 #kg/m^3
rho_i = 917 #kg/m^3
drho_dT = 1.74e-4 # kg/m^3/K approximately see mathematica notebook densities nb to convert into here maybe?
k_B = 1.38e-23 #m^2/s^2 kg/K, J/K
"kinetic velocity"
# v_kin = 3.3e-3 #m/s 
mwater =2.99e-26 #kg/h20 molecule
v_kin = np.sqrt(k_B*T_av/(2*np.pi*mwater))
"conductivity"
k_i = 2.3 #W/m/K
k_v = 2.4e-2 
k_B = 1.38e-23 #m^2/s^2 kg/K, J/K
D_v = 2.0e-5 # m^2/s
d_0 = 9.7e-10 #m
G = 50 #K/m
phi = .3
v_D_prefactor = drho_dT*D_v/rho_i # Do NOT divide by k_v!!


k_eff1D = k_v*k_i/(k_v*phi+k_i*(1-phi)) # corrected
"for 1D the local temperature is only depending on density and is the same at each pore"
v_D = k_eff1D/k_v*G*D_v/rho_i*drho_dT 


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

def set_density(a):
	phi = a


# print(v_kin)
# l_star = (2*D_v)/(v_kin*1e-4)
# print(l_star)
# print(v_kin*rho_v_av/rho_i)
# print(v_D)
# print(k_eff1D)