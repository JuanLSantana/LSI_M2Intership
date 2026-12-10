from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.admr import ADMR
from cuprates_transport.conductivity import Conductivity
from time import time
##<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<#

ttot = time()

## ADMR absolute 160 meV marching cube ///////////////////////////////////////////
params = {
    "band_name": "Nd-LSCO",
    "a": 3.75,
    "b": 3.75,
    "c": 13.2,
    "energy_scale": 160,
    "band_params":{"mu":-0.82439881, "t": 1, "tp":-0.13642799, "tpp":0.06816836, "tz":0.0614644},
    "res_xy": 40,
    "res_z": 11,
    "N_time": 500,
    "T" : 0,
    "Bamp": 0,
    "Btheta_min": 0,
    "Btheta_max": 90,
    "Btheta_step": 5,
    "Bphi_array": [0, 15, 30, 45],
    "gamma_0": 11.8232, # 12.628 (25), 11.8232 (20), 10.4308 (12), 9.4409 (6)
    "gamma_k": 75.4018, # 65.6884 (25), 75.4018 (20), 74.5853 (12), 77.74 (6)
    "power": 11.5492, # 11.6813 (25), 11.5492 (20), 13.6351 (12), 14.2606
    # "e_z":"+2*tz*cos(c*kz)"
    # "e_z":"-2 * cos(c*kz/2)*(" +\
    #             "+0.50 * tz  *  cos(kx * a / 2) * cos(ky * b / 2)" +\
    #             "-0.25 * tz2 * (cos(3 * kx * a / 2) * cos(ky * b / 2) + cos(kx * a / 2) * cos(3 * ky * b / 2))" +\
    #             "-0.50 * tz3 *  cos(3 * kx * a / 2) * cos(3 * ky * b / 2)" +\
    #             "+0.25 * tz4 * (cos(5 * kx * a / 2) * cos(ky * b / 2) + cos(kx * a / 2) * cos(5 * ky * b / 2))" +\
    #             ")",
}

## Create Bandstructure object
tband = time()
bandObject = BandStructure(**params)
bandObject.runBandStructure(printDoping=False)

print("time structure = " + str(time()-tband) + " s")

# ## Compute conductivity
ttransport = time()
condObject = Conductivity(bandObject, **params)
condObject.runTransport()
print("sigma = ", condObject.sigma)

print("time transport = " + str(time()-ttransport) + " s")

# # ## Compute ADMR
# tadmr = time()
# admr1band = ADMR([condObject], **params)
# admr1band.show_progress = False
# admr1band.runADMR()
# print("time admr = " + str(time() - tadmr) + " s")

# print("time total = " + str(time() - ttot) + " s")

# # amro1band.fileADMR(folder="sim/NdLSCO_0p24")
# admr1band.figADMR(folder="sim/NdLSCO_0p24")