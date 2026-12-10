import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import matplotlib as mpl
# from cuprates_transport.bandstructure import figDiscretizeFS2D, figMultipleFS2D
import math as mth
from matplotlib.ticker import AutoMinorLocator, MultipleLocator, FormatStrFormatter
##<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<#

mpl.rcdefaults()
mpl.rcParams['font.size'] = 12. # change the size of the font in every figure
mpl.rcParams['font.family'] = 'Arial' # font Arial in every figure
mpl.rcParams['axes.labelsize'] = 12.
mpl.rcParams['xtick.labelsize'] = 12
mpl.rcParams['ytick.labelsize'] = 12
mpl.rcParams['xtick.direction'] = "in"
mpl.rcParams['ytick.direction'] = "in"
mpl.rcParams['xtick.top'] = True
mpl.rcParams['ytick.right'] = True
mpl.rcParams['xtick.major.width'] = 0.6
mpl.rcParams['ytick.major.width'] = 0.6
mpl.rcParams['axes.linewidth'] = 0.6 # thickness of the axes lines
mpl.rcParams['pdf.fonttype'] = 3  # Output Type 3 (Type3) or Type 42 (TrueType), TrueType allows
                                    # editing the text in illustrator


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~



data = np.loadtxt('Code/rho_ab_tz_sweep.txt')
T = data[:,0]
rho_ab = data[:,1:]
rho_c = np.loadtxt('Code/rho_c_tz_sweep.txt')[:,1:]
tz = [-0.03]

cmap = mpl.cm.get_cmap("jet", len(tz))
colors = cmap(np.arange(len(tz)))
colors[-1] = (1, 0, 0, 1)

fig, ax = plt.subplots(1, 1, figsize=(6, 4))

# ax.plot(T, rho_ab, markersize = 3,marker = 'o', label=r'$\rho_{ab}$')
for i in range(len(tz)):
    # ax.plot(T, rho_ab[:,i]/rho_ab[0,i],lw = 4,c = colors[i], label=r'$t_z$ = {}'.format(tz[i]))
    ax.plot(T, rho_c[:,i]/rho_c[0,i],marker = "D",lw = 4, label=r'$t_z$ = {}'.format(tz[i]))
    # ax.plot(T, rho_c[:,i]/rho_ab[:,i],lw = 4, label=r'$t_z$ = {}'.format(tz[i]))
ax.legend()
ax.set_xlabel('T (K)')
ax.set_ylabel(r'$\rho_{c}/\rho_c(T=0)$')
# ax.set_yscale('log')
plt.tight_layout()
plt.grid()
plt.show()