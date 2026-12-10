import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import matplotlib as mpl
from cuprates_transport.bandstructure_plotting import figDiscretizeFS3D, figDiscretizeFS2D, figMultipleFS2D, VisualizeBandDiagram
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
    "dfdE_cut_percent" : 0.01,
    "N_epsilon" : 15,
}

start_time = time.time()
T = np.linspace(1, 30, 10)
# tzpp = [-0.1,-0.01,-0.001,0,0.001,0.01,0.1]
tz = [-0.1]

rho_ab = np.ndarray([len(T),len(tz)])
rho_c = np.ndarray([len(T),len(tz)])
for i,tz in enumerate(tz):
    params["band_params"]["tz"] = tz
    bandObj = BandStructure(**params,parallel=False)
    bandObj.runBandStructure(printDoping=False)

    for j,t in enumerate(T):
        params["T"] = t
        condObject = Conductivity(bandObj, **params)
        condObject.runTransport()
        sigma = condObject.sigma
        rho = linalg.inv(sigma).transpose()
        rho_ab[j,i] = rho[0,0]
        rho_c[j,i] = rho[2,2]
        print("Varying parameters: ", tz, "; Temperature: ", t, "; rho_ab: ", rho[0,0], "; rho_c: ", rho[2,2])

file_name = "Code/rho_ab_tz_sweep.txt"
np.savetxt(file_name, np.column_stack((T,rho_ab)))
file_name = "Code/rho_c_tz_sweep.txt"
np.savetxt(file_name, np.column_stack((T,rho_c)))


end_time = time.time()
print("Time taken: ", end_time - start_time)


























