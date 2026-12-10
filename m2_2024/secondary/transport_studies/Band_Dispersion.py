import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import matplotlib as mpl
from cuprates_transport.bandstructure_plotting import figDiscretizeFS3D, figDiscretizeFS2D, figMultipleFS2D


mpl.rcdefaults()
mpl.rcParams['font.size'] = 12. # change the size of the font in every figure
mpl.rcParams['font.family'] = 'Arial' # font Arial in every figure
mpl.rcParams['axes.labelsize'] = 12.
mpl.rcParams['xtick.labelsize'] = 0
mpl.rcParams['ytick.labelsize'] = 24
mpl.rcParams['xtick.direction'] = "in"
mpl.rcParams['ytick.direction'] = "in"
mpl.rcParams['xtick.top'] = True
mpl.rcParams['ytick.right'] = True
mpl.rcParams['xtick.major.width'] = 0.6
mpl.rcParams['ytick.major.width'] = 0.6
mpl.rcParams['axes.linewidth'] = 0.6 # thickness of the axes lines
mpl.rcParams['pdf.fonttype'] = 3  # Output Type 3 (Type3) or Type 42 (TrueType), TrueType allows
                                    # editing the text in illustrator

params = {
    "band_name": "Try_out",
    "a": 1,
    "b": 1,
    "c": 1,
    "energy_scale": 100,
    "band_params":{ "mu":0.0001, "t": 1, "tp":0.3, "tpp":0.1,"tz":1},
    "res_xy": 50,
    "res_z": 25,
    "N_time": 1000,
    "Bamp": 40,
    "gamma_0": 15,
    "gamma_k": 5,
    "power": 1,
    "e_xy" :   "-2*t*cos(a*kx) -2*t*cos(ky*b)",
    "e_z" : "-2*tz*cos(c*kz)",
}

# 
# Create Bandstructure object
bandObject = BandStructure(**params)

## Discretize Fermi surface
bandObject.runBandStructure(printDoping=False)


##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~SIMPLE CUBIC~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~4
kx = np.concatenate((np.linspace(np.pi/bandObject.a,0,141),np.linspace(0,np.pi/bandObject.a,100),np.ones(100)*np.pi/bandObject.a,np.ones(100)*np.pi/bandObject.a,np.linspace(np.pi/bandObject.c,0,173)))
ky = np.concatenate((np.linspace(np.pi/bandObject.b,0,141),np.zeros(100),np.linspace(0,np.pi/bandObject.b,100),np.ones(100)*np.pi/bandObject.a,np.linspace(np.pi/bandObject.c,0,173)))
kz = np.concatenate((np.zeros(141),np.zeros(100),np.zeros(100),np.linspace(0,np.pi/bandObject.c,100),np.linspace(np.pi/bandObject.c,0,173)))
s = np.arange(0,len(kx),1)
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~44



# tz = [1,0.5,0.25,0]
# # e = np.ndarray([len(tz),len(s)])
# for i,t in enumerate(tz): 
#     params["band_params"]["tz"] = t
#     bandObject = BandStructure(**params)
#     bandObject.runBandStructure(printDoping=False)

#     e[i,:] = bandObject.e_3D_func(kx,ky,kz)/bandObject.energy_scale

v = bandObject.v_3D_func(kx,ky,kz)


# fig, ax = plt.subplots()
# ax.set_ylabel(r"$\epsilon_k/t$")
# ax.plot(s, v[0][:], label='v_x',ls = "--")
# ax.plot(s, v[1][:], label='v_y',ls = "--")
# ax.plot(s, v[2][:], label='v_z',ls = "--")
# for i,t in enumerate(tz): 
#     l = ax.plot(s,e[i,:])
#     plt.setp(l,ls = "-", label = r"$t_z$ : " + str(tz[i]) + "*t")
# l = ax.plot(s[:141],np.ones(141)*(-4))
# plt.setp(l,ls = "--",c = "r",lw = 1)
# l = ax.plot(s[:241],np.ones(241)*(-1))
# plt.setp(l,ls = "--",c = "r",lw = 1)
# l = ax.plot(s[:341],np.ones(341)*(1))
# plt.setp(l,ls = "--",c = "r",lw = 1)
# l = ax.plot(s[:441],np.ones(441)*(4))
# plt.setp(l,ls = "--",c = "r",lw = 1)

# plt.legend(loc = "upper left", ncol = 2)
# plt.grid()
# plt.show()
# plt.close()
# fig.savefig("Band_Diagram_Quasi2D_SimpleCubic_OnlyNN.png")


###~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~Polar plot of 1/tau_isotr


cObj = Conductivity(bandObject, **params)
cObj.runTransport()

def gamma_k_func(cObj, kx, ky, kz=0):
    ## Make sure kx and ky are in the FBZ to compute Phi.
    a, b = cObj.bandObject.a, cObj.bandObject.b
    kx = np.remainder(kx + pi / a, 2*pi / a) - pi / a
    ky = np.remainder(ky + pi / b, 2*pi / b) - pi / b
    phi = np.arctan2(ky, kx) #+ np.pi/4
    return cObj.gamma_k * np.abs(np.cos(2*phi))**cObj.power



# Define the range and resolution for x and y
x = np.linspace(-pi/bandObject.a,pi/bandObject.a, 400)
y = np.linspace(-pi/bandObject.b,pi/bandObject.b, 400)

# Create a meshgrid for the x and y values
X, Y = np.meshgrid(x, y)

# Evaluate the function on the meshgrid
Z = gamma_k_func(cObj,X, Y)

R = np.sqrt(X**2 + Y**2)
Theta = np.arctan2(Y, X)

# Plotting

fig = plt.figure()
ax = plt.subplot(111, projection='polar')
c = ax.pcolormesh(Theta, R, Z, shading='auto')  # Use 'auto' for shading to avoid artifacts in newer matplotlib versions
ax.spines['polar'].set_visible(False)
fig.colorbar(c, label=r'$\gamma_k(\phi)$')

fig.savefig(f"polar_plot_gamma_{params['gamma_k']}_nu_{params['power']}.png")

plt.show()



