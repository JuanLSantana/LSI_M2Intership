import numpy as np
import scipy as sp
from scipy import interpolate
from scipy.ndimage import uniform_filter1d
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MultipleLocator, FormatStrFormatter
import os
import json
import pickle


mpl.rcdefaults()
mpl.rcParams['font.size'] = 18. # change the size of the font in every figure
mpl.rcParams['font.family'] = 'Arial' # font Arial in every figure
mpl.rcParams['axes.labelsize'] = 24.
mpl.rcParams['xtick.labelsize'] = 24
mpl.rcParams['ytick.labelsize'] = 0
mpl.rcParams['xtick.direction'] = "in"
mpl.rcParams['ytick.direction'] = "in"
mpl.rcParams['xtick.top'] = True
mpl.rcParams['ytick.right'] = True
mpl.rcParams['xtick.major.width'] = 0.6
mpl.rcParams['ytick.major.width'] = 0.6
mpl.rcParams['axes.linewidth'] = 0.6 # thickness of the axes lines
mpl.rcParams['pdf.fonttype'] = 42  # Output Type 3 (Type3) or Type 42 (TrueType), TrueType allows
                                    # editing the text in illustrator
 
### Comparison between both regimes of ADMR to show in the M2 soutenance as an example

data = np.loadtxt("ADMR_large_ScattRate", delimiter=' ', skiprows=1)
high_ScattRate= data[:, 1]
theta_h = data[:, 0]

data = np.loadtxt("ADMR_small_ScattRate",delimiter=' ',skiprows=1)
small_ScattRate= data[:, 1]
theta_s = data[:, 0]

fig,ax = plt.subplots(figsize=(10,8))
ax.plot(theta_s,small_ScattRate,ls = "-",lw = 1.5,c="k",label = r"$\omega_c\tau > 1$")
ax.plot(theta_h,high_ScattRate,ls = "--",lw = 1.5,c="k",label = r"$\omega_c\tau < 1$")
ax.set_ylabel(r"$\rho_{zz}$ (arb. units)")
ax.set_xlabel(r"$\theta (\degree )$")
ax.legend(fontsize =18)
ax.set_xlim(60,220)
ax.xaxis.set_major_locator(MultipleLocator(90))
ax.xaxis.set_minor_locator(AutoMinorLocator(2))
ax.yaxis.set_major_locator(MultipleLocator(3))
ax.yaxis.set_minor_locator(AutoMinorLocator(2))


fig.savefig("Comparison_to_examplify.png")
plt.show()
