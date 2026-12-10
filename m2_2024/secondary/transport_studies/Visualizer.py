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
 
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~44


with open('rhozz.txt', 'r') as f:
    content = f.read().split('---\n')
    tz = np.fromstring(content[0], sep='\n')
    Btheta = np.fromstring(content[1], sep='\n')
    # MR_flat = np.fromstring(content[2], sep='\n')
    # RH_flat = np.fromstring(content[3], sep='\n')
    rhoz_flat = np.fromstring(content[2], sep='\n')

# MR = MR_flat.reshape(np.ndarray([len(tz),len(Btheta)]).shape)
# RH = RH_flat.reshape(np.ndarray([len(tz),len(Btheta)]).shape)
rhoz = rhoz_flat.reshape(np.ndarray([len(tz),len(Btheta)]).shape)

# with open('rhozz.txt', 'r') as f:
#     content = f.read().split('---\n')
#     gamma = np.fromstring(content[0], sep='\n')
#     Btheta = np.fromstring(content[1],sep="\n")
#     rhoz_flat = np.fromstring(content[2], sep='\n')

# print(Btheta)
# rhoz = rhoz_flat.reshape(np.ndarray([len(gamma),len(Btheta)]).shape)
# print(rhoz)
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
cmap = mpl.cm.get_cmap("jet", len(tz))
colors = cmap(np.arange(len(tz)))
colors[-1] = (1, 0, 0, 1)

fig, ax = plt.subplots(1,1,figsize = (7,4.5))
# print(tz)
# print(B)
# print(MR.shape)
for i in range(len(tz)):
    l = ax.scatter(Btheta, rhoz[i, :]/rhoz[i,1], label=r"$tz$ : " + str(tz[i]), c=colors[i], marker=".")
    ax.text(0.05, 0.6, r"$\gamma_0/t$ : 15, $\gamma_k/t$ : 15"+ "\n"+r"$\phi : 15º$", transform=ax.transAxes, fontsize=21, verticalalignment='top', bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.75'))
    

    if tz[i] == 0:
        l.set_linestyle("--")
        l.set_linewidth(3)
    else:
        l.set_linestyle("-")
        l.set_linewidth(3)

ax.legend(ncol=2, loc='best', columnspacing=2, handlelength=2, fontsize=13)
plt.tight_layout()
# for i in range(len(B)):
#     l = ax.scatter(mu,RH[:,i]/RH[len(mu)//2,i],marker = "o", c = colors[i], label = r"B : " + str(B[i]))
#     plt.setp(l)

# for i in range(len(B)-1):90l.
#     l = ax.scatter(mu,RH[:,i+1],marker = "o", c = colors[i], label = r"B : " + str(B[i+1]))
#     plt.setp(l)


# for i in range(len(mu)//2):    
#     l = ax.scatter(B,np.abs(RH[i,:]+RH[-i,:]),marker = "o", c = colors[i], label = r"$\mu$ : $\pm$" + str(round(mu[i],3)))
#     plt.setp(l)


# l = ax.plot(B, parabolic(B,cuad_par[0],lin_par[0],ctant_par[0]))
# plt.setp(l,ls = "--", c="k", label = "fit: aB^2 + bB + c;  with params: \n" + "a : " + str(round(cuad_par[0],-mth.floor(mth.log10(abs(cuad_par[0]))))) + "\n"
#          + "b : " + str(round(lin_par[0],-mth.floor(mth.log10(abs(lin_par[0]))))) + "\n"+ "c : " + str(round(ctant_par[0],-mth.floor(mth.log10(abs(ctant_par[0]))))))

plt.grid()
# ax.set_xlabel("Magnetic Field (T)")


ax.set_xlabel(r"$\theta$", fontsize=14, fontweight='bold')
ax.set_ylabel(r"$\rho_{zz}(\theta)$", fontsize=14, fontweight='bold')
fig.set_size_inches(10, 8)  # Adjust the figure size as desired
ax.xaxis.labelpad = 10  # Increase the padding of the x-axis label
ax.yaxis.labelpad = 10  # Increase the padding of the y-axis label
# ax.set_yscale("log")
# ax.set_xscale("log")
# plt.legend(ncol=4, loc='best', columnspacing=2, handlelength=2)

ax.tick_params(axis='x', which='major', pad=7, length=8)
ax.tick_params(axis='y', which='major', pad=8, length=8)
ax.tick_params(axis='x', which='minor', pad=7, length=4)
ax.tick_params(axis='y', which='minor', pad=8, length=4)

xtics = 30 # space between two ticks
mxtics = xtics / 2.  # space between two minor ticks
# ytics = 1
# mytics = ytics / 2. # or "AutoMinorLocator(2)" if ytics is not fixed, just put 1 minor tick per interval
majorFormatter = FormatStrFormatter('%g') # put the format of the number of ticks
ax.xaxis.set_major_locator(MultipleLocator(xtics))
ax.xaxis.set_major_formatter(majorFormatter)
ax.xaxis.set_minor_locator(MultipleLocator(mxtics))

plt.show()
plt.close()
# fig.savefig("Figures\To_Report\MR_inplane\CubicLattice_MR_Study_vs_Mu_CloseToGamma_ForMultipleB.png")

# figp,axp = plt.subplots(3,1, figsize = (10,13))
# axp[0].scatter(mu,cuad_par,label = "cuadratic parameter")
# axp[1].scatter(mu,lin_par ,label = "linear parameter")
# axp[2].scatter(mu,ctant_par,label = "constant parameter")
# axp[0].set_xlabel(r"Fermi energy $\mu$/t")
# axp[1].set_xlabel(r"Fermi energy $\mu$/t")
# axp[2].set_xlabel(r"Fermi energy $\mu$/t")
# axp[0].set_ylabel(r"Parameters (arb. units)")
# # axp[1].set_ylabel(r"Parameters (arb. units)")
# # axp[2].set_ylabel(r"Parameters (arb. units)")
# axp[0].legend()
# axp[1].legend()
# axp[2].legend()
# axp[0].set_yscale("log")
# axp[1].set_yscale("log")
# axp[2].set_yscale("log")
# plt.show()
# figp.savefig("Fit_Parameters_MR_vs_mu_CubicLattice.pdf")