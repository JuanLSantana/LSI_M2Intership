import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import matplotlib as mpl
import math as mth
import runpy
from cuprates_transport.admr import ADMR
import scipy as sp
from lmfit import minimize, Parameters, report_fit, Model

from skimage import measure
import plotly.graph_objects as go
import plotly.io as pio
pio.renderers.default = 'browser'

### Developed by me for the Nickelates, should be of general use:




### PdCoO2 DFT band diagram, F. Lecherman - Nat.Comm. 2021

with open("Delafossites/Data/rho_c_Digitized_C.Hicks_etal.csv") as f:
    lines = f.readlines()
    data = np.loadtxt(lines[1:], delimiter=',')
    T_c = data[:, 0]
    rho_c= data[:, 1]

with open("Delafossites/Data/rho_ab_Digitized_C.Hicks_etal.csv") as f:
    lines = f.readlines()
    data = np.loadtxt(lines[1:], delimiter=',')
    T_ab = data[:, 0]
    rho_ab= data[:, 1]
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Delafossite parameters, TB model defined by Olivier Gingras, absence of the correct BZ 


#     Distance:  1
# -4.71000000000000

# Distance:  6
d_6 = "-t*cos(1.0*a*ky) - t*cos(sqrt(3)*a*kx/2 - 0.5*a*ky) - t*cos(sqrt(3)*a*kx/2 + 0.5*a*ky)"

# Distance:  10
d_10 = "tp*cos(sqrt(3)*a*kx) + tp*cos(sqrt(3)*a*kx/2 - 1.5*a*ky) + tp*cos(sqrt(3)*a*kx/2 + 1.5*a*ky)"

# Distance:  11
d_11 = "tpp*cos(2.0*a*ky) + tpp*cos(sqrt(3)*a*kx - 1.0*a*ky) + tpp*cos(sqrt(3)*a*kx + a*ky)"

# Distance:  12
d_12 = "tz*cos(sqrt(3)*a*kx/3 + c*kz/3) + tz*cos(-sqrt(3)*a*kx/6 + 0.5*a*ky + c*kz/3) + tz*cos(sqrt(3)*a*kx/6 + 0.5*a*ky - c*kz/3)"

# Distance:  13
d_13 = "tzp*cos(2*sqrt(3)*a*kx/3 - c*kz/3) + tzp*cos(sqrt(3)*a*kx/3 - 1.0*a*ky + c*kz/3) + tzp*cos(sqrt(3)*a*kx/3 + 1.0*a*ky + c*kz/3)"

# Distance:  14
d_14 = "tzpp*cos(-2*sqrt(3)*a*kx/3 + 1.0*a*ky + c*kz/3) + tzpp*cos(-sqrt(3)*a*kx/6 + 1.5*a*ky + c*kz/3) + tzpp*cos(sqrt(3)*a*kx/6 + 1.5*a*ky - c*kz/3) + tzpp*cos(2*sqrt(3)*a*kx/3 + a*ky - c*kz/3) + tzpp*cos(5*sqrt(3)*a*kx/6 - 0.5*a*ky + c*kz/3) + tzpp*cos(5*sqrt(3)*a*kx/6 + 0.5*a*ky + c*kz/3)"

# Distance:  15
d_15 = "tppp*cos(sqrt(3)*a*kx/2 - 2.5*a*ky) + tppp*cos(sqrt(3)*a*kx/2 + 2.5*a*ky) + tppp*cos(sqrt(3)*a*kx - 2.0*a*ky) + tppp*cos(sqrt(3)*a*kx + 2.0*a*ky) + tppp*cos(3*sqrt(3)*a*kx/2 - 0.5*a*ky) + tppp*cos(3*sqrt(3)*a*kx/2 + 0.5*a*ky)"

# Distance:  16
d_16 = "tz_f*cos(-7*sqrt(3)*a*kx/6 + 0.5*a*ky + c*kz/3) + tz_f*cos(sqrt(3)*a*kx/3 - 2.0*a*ky + c*kz/3) + tz_f*cos(sqrt(3)*a*kx/3 + 2*a*ky + c*kz/3) + tz_f*cos(5*sqrt(3)*a*kx/6 - 1.5*a*ky + c*kz/3) + tz_f*cos(5*sqrt(3)*a*kx/6 + 1.5*a*ky + c*kz/3) + tz_f*cos(7*sqrt(3)*a*kx/6 + 0.5*a*ky - c*kz/3)"

# Distance:  17
d_17 = "t_f*cos(3.0*a*ky) - tz_fp*cos(4*sqrt(3)*a*kx/3 + c*kz/3) + t_f*cos(3*sqrt(3)*a*kx/2 - 1.5*a*ky) + t_f*cos(3*sqrt(3)*a*kx/2 + 1.5*a*ky) - tz_fp*cos(-2*sqrt(3)*a*kx/3 + 2.0*a*ky + c*kz/3) - tz_fp*cos(2*sqrt(3)*a*kx/3 + 2.0*a*ky - c*kz/3)"

# Distance:  18
d_18 = "- tz_fpp*cos(-7*sqrt(3)*a*kx/6 + 1.5*a*ky + c*kz/3) - tz_fpp*cos(-sqrt(3)*a*kx/6 + 2.5*a*ky + c*kz/3) - tz_fpp*cos(sqrt(3)*a*kx/6 + 2.5*a*ky - c*kz/3) - tz_fpp*cos(7*sqrt(3)*a*kx/6 + 1.5*a*ky - c*kz/3) - tz_fpp*cos(4*sqrt(3)*a*kx/3 - 1.0*a*ky + c*kz/3) - tz_fpp*cos(4*sqrt(3)*a*kx/3 + a*ky + c*kz/3)"

# Distance:  19
d_19 = "-t_fp*cos(2*sqrt(3)*a*kx) - t_fp*cos(sqrt(3)*a*kx - 3.0*a*ky) - t_fp*cos(sqrt(3)*a*kx + 3.0*a*ky)"

e = " + ".join([d_6, d_10, d_11, d_12, d_13, d_14, d_15, d_16, d_17, d_18, d_19])
## Band Parameters specified in the DFT calculation (erroneous):
# { "mu":- 4.71/0.42, "t": 1, "tp":0.36/0.42, "tpp":0.24/0.42, "tppp": 0.08/0.42, "t_f": 0.04/0.42,"t_fp" : 0.04/0.42,"tz":0.02/0.42, "tzp":0.02/0.42, "tzpp":0.06/0.42, "tz_f":0.02/0.42, "tz_fp":0.02/0.42, "tz_fpp":0.04/0.42}

#~~~~~~~~~~~~~~~ Cut dispersion 


e_xy_nn = "t*(cos(a*ky) + cos(sqrt(3)*a*kx/2 - a*ky/2) + cos(-sqrt(3)*a*kx/2 - a*ky/2))"
e_xy_2nn = "tp*(cos(sqrt(3)*a*kx) + cos(sqrt(3)*a*kx/2 - 3*a*ky/2) + cos(-sqrt(3)*a*kx/2 - 3*a*ky/2))"
e_xy_3nn = "tpp*(cos(2*a*ky) + cos(sqrt(3)*a*kx - a*ky) + cos(-sqrt(3)*a*kx - a*ky))"
e_xy_4nn = "tppp*(cos(sqrt(3)*a*kx/2 - 5*a*ky/2) + cos(sqrt(3)*a*kx/2 + 5*a*ky/2) + cos(sqrt(3)*a*kx - 2*a*ky) + cos(sqrt(3)*a*kx + 2*a*ky) + cos(3*sqrt(3)*a*kx/2 - a*ky/2) + cos(3*sqrt(3)*a*kx/2+a*ky/2))"

e_z_nn = "tz*(cos(sqrt(3)*a*kx/3+c*kz/3) + cos(-sqrt(3)*a*kx/6+a*ky/2+c*kz/3) + cos(-sqrt(3)*a*kx/6-a*ky/2+c*kz/3))"
e_z_2nn = "tzp*(cos(-2*sqrt(3)*a*kx/3+c*kz/3) + cos(sqrt(3)*a*kx/3 - a*ky + c*kz/3) + cos(sqrt(3)*a*kx/3+a*ky + c*kz/3))"

### Band range for "t": 1, "tp":0.3, "tpp":0.01, "tppp": 0.01, "tz":0.01, "tzp":0.0, mu :(-1.18,4.1)

## Decent Fermi Surface similar to ARPES
# { "mu":-0.65, "t": 1, "tp":0.3, "tpp":0.1, "tppp": 0.01, "t_f": 0.04/0.42,"t_fp" : 0.02/0.42,"tz":0.03, "tzp":0.005, "tzpp":0.01/0.42, "tz_f":0.005/0.42, "tz_fp":0.005/0.42, "tz_fpp":0.002/0.42}
#### The band with the symmetry points K: (0, 4pi/3) and M: (pi/a,pi/sqrt(3)a) shows the perfect band but with a minus sign in the dispersion...
#### We can add this minus sign to the dispersion no problem I think


## Check point, getting there
# Negative tp: { "mu":0.1, "t": 1, "tp":-0.7, "tpp":-0.4, "tppp": -0.06, "t_f": 0.01,"t_fp" : 0.01,"tz":-0.27, "tzp":0.1, "tzpp":0.02, "tz_f":0.005, "tz_fp":0.002, "tz_fpp":0.001},
# Postive tp: { "mu":-1.1, "t": 1, "tp":0.7, "tpp":-0.45, "tppp": -0.05, "t_f": 0.001,"t_fp" : 0.001,"tz":0.15, "tzp":0.06, "tzpp":-0.022, "tz_f":0.002, "tz_fp":0.01, "tz_fpp":0.0075},
### tp > 0 has a 45º rotation with respect what it should be
### tp < 0 has good orientation but its too round
params = {
    "band_name": "Try_out",
    "a": 2.86,
    "b": 2.86,
    "c": 17.87,
    "energy_scale": -478.5568620157117,
    "band_params": {
        "mu":+1e-6,
        't'   :   1.0 ,
        'tp'   :   -0.03383472362571109 ,
        'tpp'   :   -0.1491386516454747 ,
        'tppp'   :   0.012705917598281193 ,
        'tz'   :   0.104480792082673 ,
        'tzp'   :   -0.104480792082673 ,
        't_f'   :   -0.0104480792082673 ,
        't_fp'   :   -0.0104480792082673 ,
        'tzpp'   :   0.0104480792082673 ,
        'tz_f'   :   -0.010657040792432645 ,
        'tz_fp'   :   -0.010657040792432645 ,
        'tz_fpp'   :   0.0104480792082673 ,
    },
    "res_xy": 25,
    "res_z": 10,
    "N_time": 1000,
    "Bamp": 0,
    "gamma_0": 3,
    "gamma_k": 0,
    "power": 1,
    "e_xy" :   e_xy_nn + " + " + e_xy_2nn + " + " + e_xy_3nn + " + " + e_xy_4nn,
    "e_z" :   e_z_nn + " + " + e_z_2nn,

    "Btheta_min" : 75, 
    "Btheta_max" : 205,
    "Btheta_step" : 5,

    "T" : 0,
    "dfdE_cut_percent" : 0.05,
    "N_epsilon" : 15,
}



pars = Parameters()
pars.add("t",      value=params["band_params"]["t"]         ,    min = -1,      max=1,      vary = True)#min = -5,    max=5  )
pars.add("tp",      value=params["band_params"]["tp"]       ,    min = -1,      max=1   ,   vary = True)#min = -5,    max=5  )
pars.add("tpp",     value=params["band_params"]["tpp"]      ,    min = -0.5,    max=0.5,    vary = True)#min = -5,      max=5  )
pars.add("tppp",    value=params["band_params"]["tppp"]     ,    min = -0.5,    max=0.5,    vary = True)#min = -3,      max=3  )
pars.add("tz",      value=params["band_params"]["tz"]       ,    min = -0.05,    max=0.05,    vary = True)#min = -2,      max=2  )
pars.add("tzp",     value=params["band_params"]["tzp"]      ,    min = -0.05,    max=0.05 ,    vary = True)#min = -1,        max=1  )
pars.add("t_f",     value=params["band_params"]["t_f"]      ,    min = -0.005,    max=0.005,  vary = True)#min = -0.5,   max=0.5)
pars.add("t_fp",    value=params["band_params"]["t_fp"]     ,    min = -0.005,    max=0.005,  vary = True)#min = -0.5,   max=0.5)
pars.add("tzpp",    value=params["band_params"]["tzpp"]     ,    min = -0.005,    max=0.005,  vary = True)#min = -0.5,   max=0.5)
pars.add("tz_f",    value=params["band_params"]["tz_f"]     ,    min = -0.005,    max=0.0051, vary = True)#min = -0.1,      max=0.1)
pars.add("tz_fp",   value=params["band_params"]["tz_fp"]    ,    min = -0.005,    max=0.0051, vary = True)#min = -0.1,      max=0.1)
pars.add("tz_fpp",  value=params["band_params"]["tz_fpp"]   ,    min = -0.005,    max=0.0051, vary = True)#min = -0.1,  max=0.1)

fig, ax = plt.subplots(2,1,figsize=(10,7))

ax[0].plot(T_c,rho_c/rho_c[0],marker = "D",lw = 3,c = "r",label = r"$\rho_{c}$")
ax[1].plot(T_ab,rho_ab/rho_ab[0],marker = "D",lw = 3,c = "k",label = r"$\rho_{ab}$")

ax[0].set_ylabel(r"$\rho_{c}$")
ax[1].set_ylabel(r"$\rho_{ab}$")
ax[0].set_xlabel("T(K)")
ax[1].set_xlabel("T(K)")
# fig.legend()
plt.show()