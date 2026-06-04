import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve


# Effective conductivities of ice and air [W/m/K]
k_i = 2.3
k_v = 2.4e-2 


# Heat flux solver
def solve_heat_flux(N, l_g, l_p, T1, G):
    """
    Solves the local heat fluxes in the 1D model with mean-field coupling

    Parameters
    ----------
    N : int
        Number of cells.
    l_g : array_like
        Grain lengths [m].
    l_p : array_like
        Pore lengths [m].
    T1 : float
        Fixed temperature at the coldest boundary [K].
    G : float
        Global temperature gradient [K/m].
    
    Returns
    -------
    T_top : ndarray
        Temperatures of the chain nodes.
    T_bot : ndarray
        Temperatures of the mean-field nodes.
    q_top : ndarray
        Chain heat fluxes q_i^(1).
    q_bot : ndarray
        Mean-field heat fluxes q_i^(2).
    q_cross : ndarray
        Transverse heat fluxes q_i^(3).
    q : float
        Total heat flux.
    k_eff : float
        Effective conductivity.
    TG_grains : ndarray
        Local grain temperature gradients.
    TG_pores : ndarray
        Local pore temperature gradients.
    """

    M = lil_matrix((4*N, 4*N))
    v = np.zeros(4*N)

    # total chain length
    L = np.sum(l_g) + np.sum(l_p)

    # temperature at the warmest boundary               
    T2 = T1 + G*L

    # ice volume fraction                              
    phi = np.sum(l_g)/L

    # mean-field resistance                         
    R_mf = (L/(2*N) * (phi/k_i + (1-phi)/k_v))  
    c = 1/R_mf

    # Resistances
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

        # Insert matrix entries
        M[2*i , 2*i-2] = a_im1
        M[2*i, 2*i] = -a_im1 - a_i - b_i
        M[2*i, 2*i+1] = b_i
        M[2*i, 2*i+2] = a_i
        M[2*i+1, 2*i-1] = c
        M[2*i+1, 2*i] = b_i
        M[2*i+1, 2*i+1] = -2*c-b_i
        M[2*i+1, 2*i+3] = c

    # Boundary conditions
    for j in [0, 1]:          # T_0^(1) and T_0^(2) = T1
        M[j, :] = 0
        M[j, j] = 1
    v[0], v[1] = T1, T1

    for j in [4*N-2, 4*N-1]:  # T_{2N-1}^(1) and T_{2N-1}^(2) = T2
        M[j, :] = 0
        M[j, j] = 1
    v[4*N-2], v[4*N-1] = T2, T2

    # Solve the matrix equation
    T = spsolve(M.tocsr(), v)

    # Local temperatures
    T_top = T[0::2] # temperatures of nodes in the chain
    T_bot = T[1::2] # temperatures of mean field nodes

    # chain heat fluxes q_i^(1)
    q_top  = np.array([(T_top[i+1] - T_top[i]) / R_1(i) for i in range(2*N - 1)]) 

    # mean field heat fluxes q_i^(2)
    q_bot  = np.array([(T_bot[i+1] - T_bot[i]) / R_mf  for i in range(2*N - 1)]) 

    # transverse heat fluxes q_i^(3) 
    q_cross = np.array([(T_bot[i] - T_top[i]) / R_2(i) for i in range(2*N)])   

    # total heat flux   
    q = np.mean(q_top + q_bot)                                                    

    # effective conductivity
    k_eff = q/G       

    # local grain temperature gradients
    TG_grains = q_top[1::2]/k_i     

    # local pore temperature gradients                                              
    TG_pores = q_top[0::2]/k_v                                                    

    return T_top, T_bot, q_top, q_bot, q_cross, q, k_eff, TG_grains, TG_pores

