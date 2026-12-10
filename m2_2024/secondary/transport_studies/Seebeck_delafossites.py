import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import matplotlib as mpl
# from cuprates_transport.bandstructure_plotting import figDiscretizeFS3D, figDiscretizeFS2D, figMultipleFS2D
import math as mth
import runpy
# from cuprates_transport.admr import ADMR

from skimage import measure
import plotly.graph_objects as go
import plotly.io as pio
pio.renderers.default = 'browser'

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~44
# Dispersion from TB, Kawamoto et. a. 2023, ARPES
e = "t*(2*cos(sqrt(3)/2*a*kx)*cos(1/2*b*ky) + cos(b*ky)) + tp*(2*cos(sqrt(3)/2*a*kx)*cos(3/2*b*ky) + cos(sqrt(3)*a*kx)) +  tz"

## e_0 = 0.4eV, t = -0.789eV, tp = 0.192eV
energy_scale = -789
params = {
    "band_name": "Try_out",
    "a": 2.86,
    "b": 2.86,
    "c": 17.87,
    "energy_scale":energy_scale,#-476.83964665736966,
    "band_params":{
                    #"mu" : -0.0, #"mu":-0.35,
                    "t" : 1 ,   #'t' : 1.0 ,
                    "tp" : 0.192/(energy_scale*1e-3),
                    "mu" : 0.4/(energy_scale*1e-3), 
                    "tz" : 1e-12
                    },
    "resolution": [25,25,10],
    # "scattering_model" = []
    "N_time": 1000,
    "Bamp": 0,
    "scattering_models" : ["isotropic"],
    "scattering_params" : {"gamma_0" : 2},
    "T" : 15,
    "band_model" : "mu + " + e,
    # "cif_file" : "Code\CoPdO2_Prim_Cell.cif",
    "dfdE_cut_percent" : 0.01,
    "N_epsilon" : 20,
}

# bO = BandStructure(**params)
# bO.march_square=True
# bO.runBandStructure()
# bO.figDiscretizeFS2D()


fig, ax = plt.subplots(figsize = (8,8))

T = np.linspace(300,800,5)
gamma_0 = [2]
for i, g in enumerate(gamma_0):
    S_xx = []
    params["scattering_params"]["gamma_0"] = g
    bandObj = BandStructure(**params,parallel=False)
    bandObj.runBandStructure(printDoping=False)
    condObject = Conductivity(bandObj, **params)
    for j,t in enumerate(T):
        params["T"] = t
        condObject.runTransport()
        sigma = condObject.sigma
        print(sigma)
        alpha = condObject.alpha
        reduced_sigma = np.delete(sigma,2,axis=0)
        reduced_sigma = np.delete(reduced_sigma,2,axis=1)
        print(reduced_sigma)
        reduced_alpha = np.delete(alpha,2,axis=0)
        reduced_alpha = np.delete(reduced_alpha,2,axis=1)
        rho = np.linalg.inv(reduced_sigma).transpose()
        Q = np.matmul(rho,reduced_alpha)
        S_xx += [Q[0,0]]
        print(r"$\gamma_0$ : ", g, "Temperature: ", params["T"], "; Seebeck : ", S_xx[j])
    ax.plot(T,S_xx,marker = "D",lw = 3, label = r"$\gamma_0$ : " + str(g))
ax.set_xlabel("T (K)")
ax.set_ylabel(r"S$_{xx}$")
ax.legend(fontsize = 9)
# fig.savefig("Seebeck_delafossites_newCuprates_Transport_KawamotoDispersion.pdf")
# plt.legend()

plt.show()