import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
##<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<#

## ADMR absolute AMPGO /////////////////////////////////////////////////////
params = {
    "band_name": "Nd-LSCO",
    "a": 3.75,
    "b": 3.75,
    "c": 13.2,
    "energy_scale": 190,
    "band_params":{"mu":-0.82439881, "t": 1, "tp":-0.13642799, "tpp":0.06816836, "tz":0.06512192},
    "res_xy": 20,
    "res_z": 7,
    "N_time": 1000,
    "Bamp": 45,
    "gamma_0": 15,
    "gamma_k": 75,
    "power": 12,
    
}

## Create Bandstructure object
bandObject = BandStructure(**params)

## Discretize Fermi surface
bandObject.runBandStructure(printDoping=True)
# bandObject.figDiscretizeFS2D()
# bandObject.figMultipleFS2D()
# bandObject.figDiscretizeFS3D()

## Compute conductivity
condObject = Conductivity(bandObject, **params)
condObject.runTransport()

# condObject.figScatteringColor()
# condObject.omegac_tau_func()
# print("omega_c * tau = " + "{:.3f}".format(condObject.omegac_tau))
condObject.figOnekft()
# condObject.figScatteringPhi(kz=0)
# # condObject.figScatteringPhi(kz=pi/bandObject.c)
# # condObject.figScatteringPhi(kz=2*pi/bandObject.c)

## MR at B = 45 T
sigma = condObject.sigma
rho = linalg.inv(sigma).transpose()
rhoxx = rho[0,0]
rhoxy = rho[0,1]
rhozz = rho[2,2]
# print("1band-------------")
# print("rhoxx =", rhoxx*1e8, "uOhm.cm")
# print("rhozz =", rhozz*1e5, "mOhm.cm")
# print("RH =", rhoxy * 1e9 / params["Bamp"], "mm^3 / C")



## MR
B_array = np.arange(0, 45, 5)
rhoxx =[]
for B in B_array:
    condObject.Bamp = B
    condObject.runTransport()
    rho = linalg.inv(condObject.sigma).transpose()
    rhoxx += [rho[0,0]]
    # print("rhoxx =", rhoxx*1e8, "uOhm.cm")

plt.scatter(B_array,rhoxx)
plt.show()
# ADMR
# Btheta = np.arange(0, 90, 5)
# for theta in Btheta:
#     condObject.Btheta = theta
#     condObject.runTransport()
#     rho = linalg.inv(sigma).transpose()
#     rhozz = rho[2,2]
#     print("rhozz =", rhozz*1e5, "mOhm.cm")

