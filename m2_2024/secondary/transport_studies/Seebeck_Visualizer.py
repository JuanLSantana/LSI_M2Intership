import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import matplotlib as mpl
from cuprates_transport.bandstructure_plotting import figDiscretizeFS3D, figDiscretizeFS2D, figMultipleFS2D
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



data = np.loadtxt('Code/AproximatedSeebeck_First_try.txt')
T = data[0]
App_Seebeck= data[1]
Seebeck = np.loadtxt('Code/Seebeck_First_try.txt')[1]


# cmap = mpl.cm.get_cmap("jet", len(t_zp))
# colors = cmap(np.arange(len(t_zp)))
# colors[-1] = (1, 0, 0, 1)

fig, ax = plt.subplots(1, 1, figsize=(6, 4))

ax.plot(T, Seebeck,marker='D', linestyle='-',lw = 4, label=r'Seebeck')
ax.plot(T, App_Seebeck,marker='D', linestyle='-',lw = 4, label=r'Approximated Seebeck')

ax.legend()
ax.set_xlabel('T (K)')
ax.set_ylabel(r'$S_{xx}$')
# ax.set_yscale('log')
plt.tight_layout()
plt.grid()
plt.show()