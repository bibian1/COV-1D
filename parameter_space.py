import numpy as np


"average temperature"
T_av = 263 #K
"average water vapor concentration"
rho_v_av = 2e-3 #kg/m^3
rho_i = 917 #kg/m^3
drho_dT = 1.74e-4 # kg/m^3/K approximately see mathematica notebook densities nb to convert into here maybe?
k_B = 1.38e-23 #m^2/s^2 kg/K, J/K
"kinetic velocity"
mwater =2.99e-26 #kg/h20 molecule
v_kin = np.sqrt(k_B*T_av/(2*np.pi*mwater))
"conductivity"
k_i = 2.3 #W/m/K
k_v = 2.4e-2
D_v = 2.0e-5 # m^2/s
d_0 = 9.7e-10 #m
G = 50 #K/m
phi = .3
v_D_prefactor = drho_dT*D_v/rho_i # Do NOT divide by k_v!!


k_eff1D = k_v*k_i/(k_v*phi+k_i*(1-phi)) # corrected
"for 1D the local temperature is only depending on density and is the same at each pore"
v_D = k_eff1D/k_v*G*D_v/rho_i*drho_dT
