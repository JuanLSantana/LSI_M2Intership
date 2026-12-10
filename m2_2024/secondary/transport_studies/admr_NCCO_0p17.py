from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
from cuprates_transport.admr import ADMR
##<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<#

## Horio et al. 2020 >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
params = {
    "band_name": "NCCO",
    "a": 3.94,
    "b": 3.94,
    "c": 12.05,
    "energy_scale": 420,
    "band_params":{"mu":0.11,
                   "t": 1,
                   "tp":-0.19,
                   "tpp":0.095,
                   "tppp":0.02,
                   "tz":-0.02,
                   "tzp":-0.025,
                   "tzpp":0.005},
    "res_xy": 20,
    "res_z": 7,
    "N_time": 500,
    "T" : 0,
    "Bamp": 45,
    "Btheta_min": 0,
    "Btheta_max": 110,
    "Btheta_step": 5,
    "Bphi_array": [0, 15, 30, 45],
    "gamma_0": 5,
    "gamma_k": 0,
    "power": 12,
    "epsilon_xy": "- 2*t*(cos(a*kx) + cos(b*ky))" +\
                  "- 4*tp*cos(a*kx)*cos(b*ky)" +\
                  "- 2*tpp*(cos(2*a*kx) + cos(2*b*ky))" +\
                  "- 4*tppp*(cos(2*a*kx)*cos(b*ky) + cos(a*kx)*cos(2*b*ky))",
    "epsilon_z": "- 2*tz*(cos(a*kx) - cos(b*ky))**2*cos(c*kz/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                 "+ 2*tzp*sin(a*kx/2)*sin(b*ky/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                 "+ 1*tzpp*(sin(2*a*kx) + sin(2*b*ky))*cos(a*kx/2)*cos(b*ky/2)",
}


## Create Bandstructure object
bandObject = BandStructure(**params)
bandObject.runBandStructure(printDoping=True)
bandObject.figMultipleFS2D()

# ## Compute conductivity
condObject = Conductivity(bandObject, **params)
condObject.runTransport()

# ## Compute ADMR
amro1band = ADMR([condObject], **params)
amro1band.runADMR()
# amro1band.fileADMR()
# amro1band.figADMR()
