import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
import matplotlib.pyplot as plt

# plt.rcParams.update({
#     "font.size": 24,          # general font size
#     "axes.titlesize": 28,     # title of axes
#     "axes.labelsize": 26,     # x and y labels
#     "xtick.labelsize": 22,    # x tick labels
#     "ytick.labelsize": 22,    # y tick labels
#     "legend.fontsize": 22,    # legend text
# })

k_i = 2.3 #W/m/K
k_v = 2.4e-2 
G = 50 #K/m
rho_i = 917 #kg/m^3
drho_dT = 1.74e-4 
D_v = 2.0e-5 # m^2/s
v_D_prefactor = D_v/rho_i*drho_dT 

def solve_heat_flux(N, l_g, l_p, T1, T2, factor = 1, r2_factor=1):
    M = lil_matrix((4*N, 4*N))
    v = np.zeros(4*N)
    L = np.sum(l_g) + np.sum(l_p)
    phi = np.sum(l_g)/L
    R_mf = (L/(2*N) * (phi/k_i + (1-phi)/k_v))*factor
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
            R_2 = r2_factor*l_g[j//2]/k_i
        else:
            R_2 = r2_factor*l_p[j//2]/k_v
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
    k_eff = q/G
    TG_grains = q_top[1::2]/k_i
    TG_pores = q_top[0::2]/k_v

    return T_top, T_bot, q_top, q_bot, q_cross, q, k_eff, TG_grains, TG_pores

def compute_v_D(TG_pores):
    N = len(TG_pores)
    v_D_arr = np.zeros(N)

    for i in range(N):
        v_D_arr[i] = v_D_prefactor * TG_pores[i]
    
    return v_D_arr

#--------------------
N = 10000

# Create a lognormal distribution pores and grains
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


L = np.sum(l_g) + np.sum(l_p) # Total chain length
phi = np.sum(l_g)/L # 
k_eff1D = k_v*k_i/(k_i*(1-phi)+k_v*phi)
R_mf = L/(2*N) * (phi/k_i + (1-phi)/k_v)
v_D_old = k_eff1D/k_v*G*D_v/rho_i*drho_dT
T1 = 263
T2 = T1 + G*L # This is not a good approx for long chains... 


########################################################################################################
# g= 1
# T_top, T_bot, q_top, q_bot, q_cross, q, k_eff, TG_grains, TG_pores = solve_heat_flux(N, l_g, l_p, T1, T2, g)
# v_D_arr = compute_v_D(TG_pores)

# # print(f"Total heat flux, new: {q}")
# # print(f"Total heat flux, old: {G*k_eff1D}")
# # print(f"Effective conductivity, new: {k_eff}")
# # print(f"Effective conductivity, old: {k_eff1D}")
# # print(f"Mean pore temperature gradient, new: {np.mean(TG_pores)}")
# # print(f"Pore temperature gradient, old: {G*k_eff/k_v}")
# # print(f"Mean grain temperature gradient, new: {np.mean(TG_grains)}")
# # print(f"Grain temperature gradient, old: {G*k_eff/k_i}")
# # print(f"Mean flux through through top rail: {np.mean(q_top)}")
# # print(f"Mean flux through bottom rail: {np.mean(q_bot)}")
# # print(f"Old vD: {v_D_old}")
# # print(f"New (mean) vD: {np.mean(v_D_arr)}")

# plt.figure(figsize = (10, 6)) #even nodes are grains
# plt.plot(np.arange(0, len(q_cross), 2), q_cross[0::2], "o", color="red", label="grain")
# plt.plot(np.arange(1, len(q_cross)+1, 2), q_cross[1::2], "o", color="blue", label="pore")
# plt.xlabel("Node position")
# plt.ylabel(r"$q_i^{(3)}$ [W/m$^2$]")
# plt.grid()
# plt.legend()
# plt.tight_layout()
# plt.title(f"Flux into the chain from the mean field, N = {N}")

# # plt.figure()
# # plt.title(r"q = $q_i^{(1)} + q_i^{(2)}$, should be constant")
# # plt.xlabel("Node position")
# # plt.ylabel("q, total heat flux")
# # plt.plot(np.arange(len(q_top)), q_top+q_bot)

# # plt.figure()
# # plt.plot(np.arange(len(T_top)), T_top)
# # plt.xlabel("Node position")
# # plt.ylabel("Temperature [K]")
# # plt.title(f"N = {N}")

# plt.figure(figsize = (10, 6))
# plt.plot(np.arange(len(q_top)), q_top, label="chain")
# plt.plot(np.arange(len(q_bot)), q_bot, label = "mean field")
# plt.xlabel("Node position")
# plt.ylabel("q [W/m$^2$]")
# plt.title(r"Heat fluxes $q_i^{(1)}$ and $q_i^{(2)},$" + f" g = {g}")
# plt.tight_layout()
# plt.legend()

# plt.show()
# ########################################################################################################
g_min = (k_i*k_v*phi*(1-phi))/(k_v*phi + k_i*(1-phi))**2
g_max = (k_v*phi + k_i*(1-phi))**2/(k_i*k_v*phi*(1-phi))
R_min = L/(2*N)*(phi*(1-phi)/(k_v*phi + k_i*(1-phi)))

# print(g_min)
# print(g_max)
# print(R_mf)
# print(R_min)
# print(g_min*R_mf)
# print(g_max*R_min)

#factors = np.logspace(np.log10(g_min), 0, 20)
# print(factors)
factors = np.logspace(-4, 2, 30)
# print(factors)


# --- Data collection ---
results = {
    'q':               np.zeros(len(factors)),
    'k_eff':           np.zeros(len(factors)),
    'TG_pore_mean':    np.zeros(len(factors)),
    'TG_pore_std':     np.zeros(len(factors)),
    'TG_grain_mean':   np.zeros(len(factors)),
    'TG_grain_std':    np.zeros(len(factors)),
    'q_top_mean':      np.zeros(len(factors)),
    'q_top_std':       np.zeros(len(factors)),
    'q_bot_mean':      np.zeros(len(factors)),
    'q_bot_std':       np.zeros(len(factors)),
    'q_cross_mean':    np.zeros(len(factors)),
    'q_cross_std':     np.zeros(len(factors)),
    'vD_mean':         np.zeros(len(factors)),
    'vD_std':          np.zeros(len(factors)),
}

for i, factor in enumerate(factors):
    T_top, T_bot, q_top, q_bot, q_cross, q, k_eff, TG_grains, TG_pores = \
        solve_heat_flux(N, l_g, l_p, T1, T2, factor=factor)
    vD_arr = compute_v_D(TG_pores)

    results['q'][i]             = q
    results['k_eff'][i]         = k_eff
    results['TG_pore_mean'][i]  = np.mean(TG_pores)
    results['TG_pore_std'][i]   = np.std(TG_pores)
    results['TG_grain_mean'][i] = np.mean(TG_grains)
    results['TG_grain_std'][i]  = np.std(TG_grains)
    results['q_top_mean'][i]    = np.mean(q_top)
    results['q_top_std'][i]     = np.std(q_top)
    results['q_bot_mean'][i]    = np.mean(q_bot)
    results['q_bot_std'][i]     = np.std(q_bot)
    results['q_cross_mean'][i]  = np.mean(np.abs(q_cross))
    results['q_cross_std'][i]   = np.std(np.abs(q_cross))
    results['vD_mean'][i]       = np.mean(vD_arr)
    results['vD_std'][i]        = np.std(vD_arr)

print(np.std(vD_arr))
# 1D reference values
q_old        = G * k_eff1D
TG_pore_old  = G * k_eff1D / k_v
TG_grain_old = G * k_eff1D / k_i
v_D_old = k_eff1D/k_v*G*D_v/rho_i*drho_dT 

# --- Colors ---
BLUE   = 'steelblue'
PURPLE = 'mediumpurple'
GREEN  = 'seagreen'
RED    = 'tomato'

XLABEL = r'$g$, where $R_\mathrm{mf} = g \cdot R_\mathrm{max}/2N$'
FS = 14  # base fontsize

def base_style(ax, ylabel, title, ref=None, ref_label=None, log_y=False):
    if ref is not None:
        ax.axhline(ref, color=RED, linestyle='--', linewidth=1.8, label=ref_label, zorder=3)
    # mark the physical interval g_min ... 1
    ax.axvline(g_min, color='#2f4b6e',    linestyle='--', linewidth=1.5, zorder=2,
               label=r'$g_\mathrm{min}$')
    ax.axvline(1.0,   color='#6e2f2f', linestyle='--', linewidth=1.5, zorder=2,
               label=r'$g=1$')
    ax.set_xscale('log')                      # g now spans many orders of magnitude
    if log_y:
        ax.set_yscale('log')
    ax.set_xlabel(XLABEL, fontsize=FS)
    ax.set_ylabel(ylabel, fontsize=FS)
    ax.set_title(title, fontsize=FS + 1)
    ax.grid(True, which='both', linestyle='--', linewidth=0.5, alpha=0.6)
    ax.legend(fontsize=FS - 1)
    ax.tick_params(labelsize=FS - 1)

def fill_plot(ax, color, mean, std, label):
    ax.plot(factors, mean, 'o-', color=color, linewidth=2, markersize=5, label=label, zorder=4)
    ax.fill_between(factors, mean - std, mean + std, alpha=0.25, color=color, label = r"$\pm1$ std")

FIGSIZE = (6, 4)

# ── Figure 1: Total heat flux ──────────────────────────────────────────────
fig, ax = plt.subplots(figsize=FIGSIZE)
ax.plot(factors, results['q'], 'o-', color=BLUE, linewidth=2, markersize=5, label='$q$')
base_style(ax, 'Heat flux [W/m²]', 'Total heat flux', log_y=True,
           ref=q_old, ref_label=r'$q_{1D}$')
plt.tight_layout()

# ── Figure 2: Effective conductivity ──────────────────────────────────────
fig, ax = plt.subplots(figsize=FIGSIZE)
ax.plot(factors, results['k_eff'], 'o-', color=BLUE, linewidth=2, markersize=5, label=r'$k_\mathrm{eff}$')
base_style(ax, '[W/mK]', 'Effective conductivity', log_y=True,
           ref=k_eff1D, ref_label=r'$k_\mathrm{eff}^\mathrm{1D}$')
plt.tight_layout()

# ── Figure 3: Pore ∇T ─────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=FIGSIZE)
fill_plot(ax, BLUE, results['TG_pore_mean'], results['TG_pore_std'], r'$ \langle \nabla T_p \rangle $')
base_style(ax, '[K/m]', r'Mean pore temperature gradient',
           ref=TG_pore_old, ref_label='1D ref')
plt.tight_layout()

# ── Figure 4: Grain ∇T ────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=FIGSIZE)
fill_plot(ax, PURPLE, results['TG_grain_mean'], results['TG_grain_std'], r'$ \langle \nabla T_g \rangle $')
base_style(ax, '[K/m]', r'Mean grain temperature gradient',
           ref=TG_grain_old, ref_label='1D ref')
plt.tight_layout()

# ── Figure 5: Drift velocity ───────────────────────────────────────────────
fig, ax = plt.subplots(figsize=FIGSIZE)
fill_plot(ax, BLUE, results['vD_mean'], results['vD_std'], r'$\langle v_{D, i} \rangle $')
base_style(ax, '[m/s]', r'$v_D$ as a function of mean field strength',
           ref=v_D_old, ref_label=r'$v_D^\mathrm{1D}$')
plt.tight_layout()

# ── Figure 6: q_top ───────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=FIGSIZE)
fill_plot(ax, BLUE, results['q_top_mean'], results['q_top_std'], r'$\langle q_\mathrm{i}^{(1)} \rangle$')
base_style(ax, 'Heat flux [W/m²]', r'Average flux through the chain',
           ref=q_old, ref_label=r'$q_{1D}$')
plt.tight_layout()

# ── Figure 7: q_bot (log y) ───────────────────────────────────────────────
fig, ax = plt.subplots(figsize=FIGSIZE)
fill_plot(ax, PURPLE, results['q_bot_mean'], results['q_bot_std'], r'$\langle q_\mathrm{i}^{(2)} \rangle$')
base_style(ax, 'Heat flux [W/m²]', r'Average flux through the mean field', log_y=True)
plt.tight_layout()

# ── Figure 8: q_cross (log y) ─────────────────────────────────────────────
fig, ax = plt.subplots(figsize=FIGSIZE)
fill_plot(ax, GREEN, results['q_cross_mean'], results['q_cross_std'], r'$\langle |q_\mathrm{i}^{(3)}| \rangle$')
base_style(ax, 'Heat flux [W/m²]', r'Transversal flux $|q^{(3)}|$', log_y=False)
plt.tight_layout()

# ── Figure 9: Total thermal resistance L / k_eff ──────────────────────────
R_eff     = L / results['k_eff']          
R_eff_1D  = L / k_eff1D                   

fig, ax = plt.subplots(figsize=FIGSIZE)
ax.plot(factors, R_eff, 'o-', color=BLUE, linewidth=2, markersize=5,
        label=r'$L/k_\mathrm{eff}$')
base_style(ax,
           ylabel=r'$R_{eff}$  [m²K/W]',
           title=r'Total thermal resistance $R_{eff}$',
           log_y=True,
           ref=R_eff_1D,
           ref_label=r'$L/k_\mathrm{eff}^\mathrm{1D}$')
plt.tight_layout()

plt.show()