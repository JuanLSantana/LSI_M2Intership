from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
from cuprates_transport.admr import ADMR
import numpy as np
import matplotlib.pyplot as plt
import time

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
    "Bamp": 0,
    "Btheta_min": 0,
    "Btheta_max": 110,
    "Btheta_step": 5,
    "Bphi_array": [0, 15, 30, 45],
    "gamma_0": 5,
    "gamma_k": 0,
    "power": 12,
    "e_xy": "- 2*t*(cos(a*kx) + cos(b*ky))" +\
                  "- 4*tp*cos(a*kx)*cos(b*ky)" +\
                  "- 2*tpp*(cos(2*a*kx) + cos(2*b*ky))" +\
                  "- 4*tppp*(cos(2*a*kx)*cos(b*ky) + cos(a*kx)*cos(2*b*ky))",
    "e_z": "- 2*tz*(cos(a*kx) - cos(b*ky))**2*cos(c*kz/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                 "+ 2*tzp*sin(a*kx/2)*sin(b*ky/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                 "+ 1*tzpp*(sin(2*a*kx) + sin(2*b*ky))*cos(a*kx/2)*cos(b*ky/2)",
    "dfdE_cut_percent": 0.02,
    "N_epsilon": 20,
}


## Create Bandstructure object
# bandObject = BandStructure(**params)
# bandObject.runBandStructure(printDoping=True)
# bandObject.figMultipleFS2D()

# # ## Compute conductivity
# condObject = Conductivity(bandObject, **params)
# condObject.runTransport()
# sigma = condObject.sigma
# alpha = condObject.alpha

# # ## Compute ADMR
# amro1band = ADMR([condObject], **params)
# amro1band.runADMR()
# # amro1band.fileADMR()
# amro1band.figADMR()

### Compute Seebeck
# fig, ax = plt.subplots(1, 1, figsize=(6, 4))
# fig2,ax2 = plt.subplots(1, 1, figsize=(6, 4))


# T = np.linspace(1e-6, 10, 10)

# tau = [0.5,1,2]
# params["Bamp"] = 0
# for w in tau:
#     params["gamma_0"] = w
#     Seebeck = []
#     Seebeck_aprox = []
#     for t in T:
#         params["T"] = t
#         bandObject = BandStructure(**params)
#         bandObject.runBandStructure(printDoping=False)
#         condObject = Conductivity(bandObject, **params)
#         condObject.runTransport()
#         sigma = condObject.sigma
#         rho = np.linalg.inv(sigma).transpose()
#         alpha = condObject.alpha
#         Seebeck_aprox += [alpha[0,0]/(sigma[0,0])]
#         Seebeck += [np.matmul(rho, alpha)[0,0]]
#         print("Temperature: ", t, "Seebeck: ", Seebeck, "Aproximated Seebeck: ", Seebeck_aprox)
#     ax.plot(T, Seebeck,marker='D', linestyle='-',lw = 4, label=r'$1/\tau_0 : $'+ str(w))
#     # ax2.plot(T, Seebeck_aprox,marker='D', linestyle='-',lw = 4, label=r'$1/\tau_0 : $'+ str(w))

# file_name = "Code/AproximatedSeebeck_First_try.txt"
# np.savetxt(file_name, ([T,Seebeck_aprox]))
# file_name = "Code/Seebeck_First_try.txt"
# np.savetxt(file_name, ([T,Seebeck]))



# ax.plot(T, Seebeck,marker='D', linestyle='-',lw = 4, label=r'Seebeck')
# ax.plot(T, Seebeck_aprox,marker='D', linestyle='-',lw = 4, label=r'Approximated Seebeck')

# ax.legend()
# plt.title("Seebeck")
# ax.set_xlabel('T (K)')
# ax.set_ylabel(r'$S_{xx}$')

# # plt.title("Approximated Seebeck")
# # ax2.legend()
# # ax2.set_xlabel('T (K)')
# # ax2.set_ylabel(r'$S_{xx}$')

# # ax.set_yscale('log')
# plt.tight_layout()
# plt.grid()
# plt.show()

start_time = time.time()
T = np.linspace(1, 30, 30)
# tzpp = [-0.1,-0.01,-0.001,0,0.001,0.01,0.1]
gamma_0 = [0.01,0.1,0.5,3]
rho_ab = np.ndarray([len(T),len(gamma_0)])
rho_c = np.ndarray([len(T),len(gamma_0)])
for i,tz in enumerate(gamma_0):
    params["gamma_0"] = tz
    bandObj = BandStructure(**params,parallel=False)
    bandObj.runBandStructure(printDoping=False)

    for j,t in enumerate(T):
        params["T"] = t
        condObject = Conductivity(bandObj, **params)
        condObject.runTransport()
        sigma = condObject.sigma
        rho = np.linalg.inv(sigma).transpose()
        rho_ab[j,i] = rho[0,0]
        rho_c[j,i] = rho[2,2]
        print("Inter-plane hopping: ", tz, "Temperature: ", t, "; rho_ab: ", rho[0,0], "; rho_c: ", rho[2,2])

file_name = "Code/rho_ab_tz_sweep.txt"
np.savetxt(file_name, np.column_stack((T,rho_ab)))
file_name = "Code/rho_c_tz_sweep.txt"
np.savetxt(file_name, np.column_stack((T,rho_c)))


end_time = time.time()
print("Time taken: ", end_time - start_time)