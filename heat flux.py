import numpy as np
import parameter_space as ps
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve


def solve_heat_flux(N, l_g, l_p):
    M = lil_matrix((2*N, 2*N))
    v = np.zeros(2*N)
    grad = (ps.k_v - ps.k_i)*ps.G

    # Create the matrix M and vector v
    for i in range(N):

        # Periodic BC
        im1 = (i-1)%N
        tim1 = (2*i-1)%(2*N)
        tip1 = (2*i+1)%(2*N)
        tip2 = (2*i+2)%(2*N)

        # Define a, b
        a_i = ps.k_i/l_g[i]
        b_i = ps.k_v/l_p[i]
        b_im1 = ps.k_v/l_p[im1]
        a_av = ps.k_i/np.mean(l_g)
        b_av = ps.k_v/np.mean(l_p)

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
    print(type(eta))

    return eta


N = 6

meanx_g = 1e-4
var_g = meanx_g**2
mu_g = np.log(meanx_g**2/np.sqrt(var_g+meanx_g**2))
sigma_g = np.sqrt(np.log(1+var_g/meanx_g**2))
l_g = np.random.lognormal(mu_g, sigma_g , N)
meanx_p = 3e-4
var_p = meanx_p**2
mu_p = np.log(meanx_p**2/np.sqrt(var_p+meanx_p**2))
sigma_p = np.sqrt(np.log(1+var_p/meanx_p**2))
l_p = np.random.lognormal(mu_p, sigma_p, N)


solve_heat_flux(N, l_g, l_p)