import numpy as np
import matplotlib.pyplot as plt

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

k_eff1D = k_v*k_i/(k_v*phi+k_i*(1-phi)) # corrected
"for 1D the local temperature is only depending on density and is the same at each pore"
v_D = k_eff1D/k_v*G*D_v/rho_i*drho_dT 

def v(alpha, l):
    return v_D/(1 + 2*D_v/(l*v_kin*alpha))



alpha = np.logspace(-1, -5, 5)
l = np.logspace(-5, 5, 1000)


fig, ax = plt.subplots(1, 1)

for a in alpha:
    ax.plot(l, v(a, l**2), label=str(a))

ax.set_xscale("log")
ax.set_yscale("log")
ax.grid()
plt.legend()
plt.show()