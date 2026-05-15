import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
import matplotlib.pyplot as plt

k_i = 2.3 #W/m/K
k_v = 2.4e-2 
G = 50 #K/m
rho_i = 917 #kg/m^3
drho_dT = 1.74e-4 
D_v = 2.0e-5 # m^2/s
v_D_prefactor = D_v/rho_i*drho_dT 

def solve_heat_flux(N, l_g, l_p, T1, T2):
    M = lil_matrix((4*N, 4*N))
    v = np.zeros(4*N)
    L = np.sum(l_g) + np.sum(l_p)
    phi = np.sum(l_g)/L
    R_mf = L/(2*N) * (phi/k_i + (1-phi)/k_v)
    c = 1/R_mf

    # Resistors
    def R_1(j):
        if j%2 == 0: # even
            R_1 = (1/2)*(l_g[j//2]/k_i + l_p[j//2]/k_v)
        else: # odd
            R_1 = (1/2)*(l_g[(j+1)//2]/k_i + l_p[(j-1)//2]/k_v)
        return R_1

    def R_2(j):
        if j%2 == 0:
            R_2 = l_g[j//2]/k_i
        else:
            R_2 = l_p[j//2]/k_v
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
    T_bot = T[1::2] # temperatures of mean field nodes

    # Heat fluxes 
    q_top  = np.array([(T_top[i+1] - T_top[i]) / R_1(i) for i in range(2*N - 1)])
    q_bot  = np.array([(T_bot[i+1] - T_bot[i]) / R_mf  for i in range(2*N - 1)])
    q_cross = np.array([(T_bot[i] - T_top[i]) / R_2(i) for i in range(2*N)])
    q = np.mean(q_top + q_bot) # total heat flux
    k_eff = q*L/(T2-T1)
    TG_grains = q_top[1::2]/k_i
    TG_pores = q_top[0::2]/k_v

    return T_top, T_bot, q_top, q_bot, q_cross, q, k_eff, TG_grains, TG_pores


#--------------------
N = 30

# Create pores and grains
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


L = np.sum(l_g) + np.sum(l_p)
phi = np.sum(l_g)/L
k_eff1D = k_v*k_i/(k_v*(1-phi)+k_i*phi)
T1 = 263
T2 = T1 + G*L # This is not a good approx for long chains... 


T_top, T_bot, q_top, q_bot, q_cross, q, k_eff, TG_grains, TG_pores = solve_heat_flux(N, l_g, l_p, T1, T2)

print(f"Total heat flux, new: {q}")
print(f"Total heat flux, old: {G*k_eff1D}")
print(f"Effective conductivity, new: {k_eff}")
print(f"Effective conductivity, old: {k_eff1D}")
print(f"Mean pore temperature gradient, new: {np.mean(TG_pores)}")
print(f"Pore temperature gradient, old: {G*k_eff/k_v}")
print(f"Mean grain temperature gradient, new: {np.mean(TG_grains)}")
print(f"Grain temperature gradient, old: {G*k_eff/k_i}")
print(f"Mean flux through through top rail: {np.mean(q_top)}")
print(f"Mean flux through bottom rail: {np.mean(q_bot)}")

plt.figure() #even nodes are grains
plt.plot(np.arange(0, len(q_cross), 2), q_cross[0::2], "o", color="red", label="grain")
plt.plot(np.arange(1, len(q_cross)+1, 2), q_cross[1::2], "o", color="blue", label="pore")
plt.xlabel("Node position")
plt.ylabel("q^(3) [W/m^2]")
plt.grid()
plt.legend()
plt.title(f"Flux into the chain from the mean field, N = {N}")

plt.figure()
plt.title(r"q = $q_i^{(1)} + q_i^{(2)}$, should be constant")
plt.xlabel("Node position")
plt.ylabel("q, total heat flux")
plt.plot(np.arange(len(q_top)), q_top+q_bot)

plt.figure()
plt.plot(np.arange(len(T_top)), T_top)
plt.xlabel("Node position")
plt.ylabel("Temperature [K]")
plt.title(f"N = {N}")

plt.figure()
plt.plot(np.arange(len(q_top)), q_top, label="top rail (chain)")
plt.plot(np.arange(len(q_bot)), q_bot, label = "bottom rail (mean field)")
plt.xlabel("Node position")
plt.ylabel("q")
plt.title("Heat fluxes q_i^(1) and q_i^(2)")
plt.legend()

plt.show()