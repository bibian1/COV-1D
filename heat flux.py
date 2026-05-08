import numpy as np
#import parameter_space as ps
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
import matplotlib.pyplot as plt

k_i = 2.3 #W/m/K
k_v = 2.4e-2 
G = -50 #K/m
rho_i = 917 #kg/m^3
drho_dT = 1.74e-4 
D_v = 2.0e-5 # m^2/s
v_D_prefactor = D_v/rho_i*drho_dT 

def solve_heat_flux(N, l_g, l_p):
    M = lil_matrix((2*N, 2*N))
    v = np.zeros(2*N)
    grad = (k_i - k_v)*G

    # Create the matrix M and vector v
    for i in range(N):

        # Periodic BC
        im1 = (i-1)%N
        tim1 = (2*i-1)%(2*N)
        tip1 = (2*i+1)%(2*N)
        tip2 = (2*i+2)%(2*N)

        # Define a, b
        a_i = k_i/l_g[i]
        b_i = k_v/l_p[i]
        b_im1 = k_v/l_p[im1]
        a_av = k_i/np.mean(l_g)
        b_av = k_v/np.mean(l_p)

        # Insert matrix elements. 0-indexing, not 1-indexing as in thesis.
        # eta_i^g has index 2i, eta_i^p has index 2i + 1
        M[2*i , 2*i] = a_i + b_im1 + a_av
        M[2*i, tip1] = -a_i
        M[2*i, tim1] = -b_im1
        M[tip1, 2*i] = -a_i
        M[tip1, tip1] = a_i + b_i + b_av
        M[tip1, tip2] = -b_i

        # Insert vector element
        v[2*i] = grad
        v[tip1] = -grad
    
    # M[-1, :] = 1.0
    # v[-1]    = 0.0
    #print(M)

    # Solve matrix equation
    eta = spsolve(M.tocsr(), v)

    return eta

def compute_v_D(N, l_g, l_p):
    eta = solve_heat_flux(N, l_g, l_p)
    v_D_arr = np.zeros(N)

    for i in range(N):
        v_D_arr[i] = v_D_prefactor * ((eta[(2*i+2)%(2*N)] - eta[(2*i+1)%(2*N)])/l_p[i] + G)
    
    return v_D_arr


#--------------------
N = 3000

meanx_g = 1.8e-4
var_g = 1.3266e-4**2
mu_g = np.log(meanx_g**2/np.sqrt(var_g+meanx_g**2))
sigma_g = np.sqrt(np.log(1+var_g/meanx_g**2))
l_g = np.random.lognormal(mu_g, sigma_g , N)
meanx_p = 3.7e-4
var_p = 3.3630e-4**2
mu_p = np.log(meanx_p**2/np.sqrt(var_p+meanx_p**2))
sigma_p = np.sqrt(np.log(1+var_p/meanx_p**2))
l_p = np.random.lognormal(mu_p, sigma_p, N)


phi = meanx_g/(meanx_g + meanx_p)
k_eff1D = k_v*k_i/(k_v*(1-phi)+k_i*phi)
v_D = k_eff1D/k_v*G*D_v/rho_i*drho_dT 


eta = solve_heat_flux(N, l_g, l_p)
v_D_arr = compute_v_D(N, l_g, l_p)

print(np.mean(v_D_arr)/v_D) # Reduced to 0.6 v_D
print(-np.std(v_D_arr)/np.mean(v_D_arr))

plt.hist(-v_D_arr, bins=20)
plt.show()