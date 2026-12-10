import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import matplotlib as mpl
# from cuprates_transport.bandstructure import figDiscretizeFS3D, figDiscretizeFS2D, figMultipleFS2D, VisualizeBandDiagram
import math as mth
import runpy
from cuprates_transport.admr import ADMR

from skimage import measure
import plotly.graph_objects as go
import plotly.io as pio
pio.renderers.default = 'browser'

import time

### Dispersion~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

e_xy_nn = "t*(cos(a*ky) + cos(sqrt(3)*a*kx/2 - a*ky/2) + cos(-sqrt(3)*a*kx/2 - a*ky/2))"
e_xy_2nn = "tp*(cos(sqrt(3)*a*kx) + cos(sqrt(3)*a*kx/2 - 3*a*ky/2) + cos(-sqrt(3)*a*kx/2 - 3*a*ky/2))"
e_xy_3nn = "tpp*(cos(2*a*ky) + cos(sqrt(3)*a*kx - a*ky) + cos(-sqrt(3)*a*kx - a*ky))"
e_xy_4nn = "tppp*(cos(sqrt(3)*a*kx/2 - 5*a*ky/2) + cos(sqrt(3)*a*kx/2 + 5*a*ky/2) + cos(sqrt(3)*a*kx - 2*a*ky) + cos(sqrt(3)*a*kx + 2*a*ky) + cos(3*sqrt(3)*a*kx/2 - a*ky/2) + cos(3*sqrt(3)*a*kx/2+a*ky/2))"

e_z_nn = "tz*(cos(sqrt(3)*a*kx/3+c*kz/3) + cos(-sqrt(3)*a*kx/6+a*ky/2+c*kz/3) + cos(-sqrt(3)*a*kx/6-a*ky/2+c*kz/3))"
e_z_2nn = "tzp*(cos(-2*sqrt(3)*a*kx/3+c*kz/3) + cos(sqrt(3)*a*kx/3 - a*ky + c*kz/3) + cos(sqrt(3)*a*kx/3+a*ky + c*kz/3))"


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

params = {
    "band_name": "Try_out",
    "a": 2.86,
    "b": 2.86,
    "c": 17.87,
    "energy_scale":-476.83964665736966,
    "band_params":{
    "mu":-0.35,
    't' : 1.0 ,
    'tp' : -0.044344122151911115 ,
    'tpp' : -0.1325595408156171 ,
    'tppp' : 0.0020714352142975996 ,
    'tz' : 1,#-0.06291423167158817 ,
    'tzp' : 0 ,
    't_f' : -0.0 ,
    't_fp' : -0.0 ,
    'tzpp' : -0.0 ,
    'tz_f' : -0.0 ,
    'tz_fp' : -0.0 ,
    'tz_fpp' : -0.0 ,
    },
    "res_xy": 45,
    "res_z": 20,
    "N_time": 1000,
    "Bamp": 0,
    "gamma_0": 0.5,
    "gamma_k": 0.,
    "power": 0,
    "e_xy" :  e_xy_nn + " + " + e_xy_2nn + " + " + e_xy_3nn + " + " + e_xy_4nn,
    "e_z" :   e_z_nn + " + " + e_z_2nn,
    "Btheta_step" : 2,
    "Btheta_min" : 40,
    "Btheta_max" : 130,
    "Bphi_array" : [0],
    "T" : 0,
    "dfdE_cut_percent" : 0.05,
    "N_epsilon" : 15,
    "scattering_models" : ["isotropic"],
    "scattering_params" : {"gamma_0":1}
}

def rho(tz,T):
    params["band_params"]["tz"] = tz
    params["T"] = T

    bandObj = BandStructure(**params,parallel=False)
    bandObj.runBandStructure(printDoping=False)
    condObject = Conductivity(bandObj, **params)
    condObject.runTransport()
    sigma = condObject.sigma
    rho = linalg.inv(sigma).transpose()
    return rho[0,0], rho[2,2]


tz_edges = np.linspace(-0.11,0.11,21)
T_edges = np.linspace(0,30,21)


start_time = time.time()

# T_grid, tz_grid = np.meshgrid(T,tz)


tz_centers = (tz_edges[:-1] + tz_edges[1:]) / 2
T_centers = (T_edges[:-1] + T_edges[1:]) / 2


rho_c_grid = np.zeros((len(tz_centers), len(T_centers)))
for i,t in enumerate(tz_centers):
    if t == 0:
        t = 1e-16
    for j,temp in enumerate(T_centers):
        _ , rho_c_grid[-i,-j] = rho(t,temp)
        print("Printing colormap -> tz : ", t, "; T : ", temp)
    rho_c_grid[-i,:] = rho_c_grid[-i,:]/rho_c_grid[-i,0]

print(rho_c_grid)
fig, ax = plt.subplots(figsize=(10, 10))
c = ax.pcolormesh(T_edges, tz_edges, rho_c_grid, shading='auto', cmap='viridis')
fig.colorbar(c, ax=ax,label= r'$\rho_c$')
# T_labels = [f"{value:.2e}" for value in T_centers]
tz_labels = [f"{value:.2e}" for value in tz_centers]
ax.set_xticks(T_centers)
ax.set_yticks(tz_centers)
ax.set_xticklabels(T_centers)
ax.set_yticklabels(tz_labels)
ax.set_xlabel('T')
ax.set_ylabel('tz')
# fig.savefig("Space_Params_tzVsT.pdf")
plt.show()

end_time = time.time()
print("Time taken: ", end_time - start_time)
    