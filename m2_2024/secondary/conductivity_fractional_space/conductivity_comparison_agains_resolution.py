import numpy as np
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
from cuprates_transport.Overrides_for_testing import BandStructure_FractionalSpace
import matplotlib.pyplot as plt
from cuprates_transport.translation_back_FBZ import print_BZ

def fs_from_transport_package(mat, res = 50):
    global field
    if mat == 'NdLSCO':
        # params = {
        #     "band_name": "Nd-LSCO",
        #     "a": 3.75,
        #     "b": 3.75,
        #     "c": 13.2,
        #     "energy_scale": 190,
        #     "band_params":{"mu":-0.82439881, "t": 1, "tp":-0.13642799, "tpp":0.06816836, "tz":0.06512192},
        #     "res_xy": res,
        #     "res_z": res,
        #     "N_time": 1000,
        #     "Bamp": field,
        #     "gamma_0": 15,
        #     "gamma_k": 75,
        #     "power": 12,
        #     "T" : 0,
        #     "cif_file" : ""
        #     }    
        params = {
            "band_name": "Nd-LSCO",
            "a": 3.99,
            "b": 3.99,
            "c": 12.51,
            "energy_scale": 160,
            "band_params":{"mu":-0.82439881, "t": 1, "tp":-0.13642799, "tpp":0.06816836, "tz":0.0614644},
            "res_xy": res,
            "res_z": res,
            "N_time": 500,
            "T" : 0,
            "Bamp": field,
            "gamma_0": 11.8232, # 12.628 (25), 11.8232 (20), 10.4308 (12), 9.4409 (6)
            "gamma_k": 75.4018, # 65.6884 (25), 75.4018 (20), 74.5853 (12), 77.74 (6)
            "power": 11.5492, # 11.6813 (25), 11.5492 (20), 13.6351 (12), 14.2606
            }        
    elif mat == 'NCCO':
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
        "res_xy": res,
        "res_z": res,
        "gamma_0": 5,
        "gamma_k": 0,
        "power": 12,
        'Bamp' : field,
        'T' : 0,
        "tight_binding": "- 2*t*(cos(a*kx) + cos(b*ky))" +\
                      "- 4*tp*cos(a*kx)*cos(b*ky)" +\
                      "- 2*tpp*(cos(2*a*kx) + cos(2*b*ky))" +\
                      "- 4*tppp*(cos(2*a*kx)*cos(b*ky) + cos(a*kx)*cos(2*b*ky))" +\
                        "- 2*tz*(cos(a*kx) - cos(b*ky))**2*cos(c*kz/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                     "+ 2*tzp*sin(a*kx/2)*sin(b*ky/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                     "+ 1*tzpp*(sin(2*a*kx) + sin(2*b*ky))*cos(a*kx/2)*cos(b*ky/2)",
        "cif_file" : ""
        }
    elif mat=='PdCoO2':
        energy_scale = -789
        e = "t*(2*cos(sqrt(3)/2*a*kx)*cos(1/2*b*ky) + cos(b*ky)) + tp*(2*cos(sqrt(3)/2*a*kx)*cos(3/2*b*ky) + cos(sqrt(3)*a*kx)) + tpp"
        params = {
            "band_name": "Try_out",
            "a": 2.86,
            "b": 2.86,
            "c": 17.87,
            "energy_scale":energy_scale,#-476.83964665736966,
            "band_params":{
                            "mu" : -0.0, 
                            "t" : 1 ,
                            "tp" : 0.192/(energy_scale*1e-3),
                            "tpp" : 0.4/(energy_scale*1e-3),
                            'tz' : 0.01,

            },
        "res_xy": res,
        "res_z": res,
        "N_time": 1000,
        "Bamp": field,
        "gamma_0": 2,
        "gamma_k": 0.,
        "power": 0,
        "T" : 0,
        "tight_binding" : "mu + " + e + " + tz*cos(c*kz)",
        "cif_file" : "",
        }
    ## Create Bandstructure object
    bandObject = BandStructure(**params)
    bandObject.runBandStructure(printDoping=False)

    condObject = Conductivity(bandObject, **params)
    condObject.runTransport()
    sigma = condObject.sigma

    return sigma

def fs_from_overridden_package(mat, res = 50):
    global field
    if mat == 'NdLSCO':
        # params = {
        #     "band_name": "Nd-LSCO",
        #     "a": 3.75,
        #     "b": 3.75,
        #     "c": 13.2,
        #     "energy_scale": 190,
        #     "band_params":{"mu":-0.82439881, "t": 1, "tp":-0.13642799, "tpp":0.06816836, "tz":0.06512192},
        #     "res_xy": res,
        #     "res_z": res,
        #     "N_time": 1000,
        #     "Bamp": field,
        #     "gamma_0": 15,
        #     "gamma_k": 75,
        #     "power": 12,
        #     "T" : 0,
        #     "cif_file" : "Mapping_to_cube_and_back_approach/Comparison_with_direct_rectangular_meshgrid/LaNdCuO4.cif"
        #     }
        params = {
            "band_name": "Nd-LSCO",
            "a": 3.99,
            "b": 3.99,
            "c": 12.51,
            "energy_scale": 160,
            "band_params":{"mu":-0.82439881, "t": 1, "tp":-0.13642799, "tpp":0.06816836, "tz":0.0614644},
            "res_xy": res,
            "res_z": res,
            "N_time": 500,
            "T" : 0,
            "Bamp": field,
            "gamma_0": 11.8232, # 12.628 (25), 11.8232 (20), 10.4308 (12), 9.4409 (6)
            "gamma_k": 75.4018, # 65.6884 (25), 75.4018 (20), 74.5853 (12), 77.74 (6)
            "power": 11.5492, # 11.6813 (25), 11.5492 (20), 13.6351 (12), 14.2606
            "cif_file" : "Mapping_to_cube_and_back_approach/Comparison_with_direct_rectangular_meshgrid/LaNdCuO4.cif"
            }          
    elif mat == 'NCCO':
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
        "res_xy": res,
        "res_z": res,
        "gamma_0": 5,
        "gamma_k": 0,
        "power": 12,
        'Bamp' : field,
        'T' : 0,
        "tight_binding": "- 2*t*(cos(a*kx) + cos(b*ky))" +\
                      "- 4*tp*cos(a*kx)*cos(b*ky)" +\
                      "- 2*tpp*(cos(2*a*kx) + cos(2*b*ky))" +\
                      "- 4*tppp*(cos(2*a*kx)*cos(b*ky) + cos(a*kx)*cos(2*b*ky))" +\
                        "- 2*tz*(cos(a*kx) - cos(b*ky))**2*cos(c*kz/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                     "+ 2*tzp*sin(a*kx/2)*sin(b*ky/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                     "+ 1*tzpp*(sin(2*a*kx) + sin(2*b*ky))*cos(a*kx/2)*cos(b*ky/2)",
        
        "cif_file" : "Mapping_to_cube_and_back_approach/Comparison_with_direct_rectangular_meshgrid/Nd2CuO4.cif"
        }
    elif mat=='PdCoO2':
        energy_scale = -789
        e = "t*(2*cos(sqrt(3)/2*a*kx)*cos(1/2*b*ky) + cos(b*ky)) + tp*(2*cos(sqrt(3)/2*a*kx)*cos(3/2*b*ky) + cos(sqrt(3)*a*kx)) + tpp"
        params = {
            "band_name": "Try_out",
            "a": 2.86,
            "b": 2.86,
            "c": 17.87,
            "energy_scale":energy_scale,#-476.83964665736966,
            "band_params":{
                            "mu" : -0.0, 
                            "t" : 1 ,
                            "tp" : 0.192/(energy_scale*1e-3),
                            "tpp" : 0.4/(energy_scale*1e-3),
                            'tz' : 0.01,

            },
        "res_xy": res,
        "res_z": res,
        "N_time": 1000,
        "Bamp": field,
        "gamma_0": 2,
        "gamma_k": 0.,
        "power": 0,
        "T" : 0,
        "tight_binding" : "mu + " + e + " + tz*cos(c*kz)",
        "cif_file" : "cif_files/CoPdO2_Prim_Cell.cif",
        }
    ## Create Bandstructure object
    bandObject = BandStructure_FractionalSpace(params)
    bandObject.runBandStructure(printDoping=False)

    condObject = Conductivity(bandObject, **params)
    condObject.runTransport()
    sigma = condObject.sigma
    
    return sigma

field = 0.1
res = [int(n) for n in np.linspace(10,250,15)]

diff_diag = []
diff_diag_fs = []
off_diag = []
off_diag_fs = []
s_yz = []
s_fs_yz = []
s_xz = []
s_fs_xz = []


s_xy = []
s_yx = []
s_xy_fs = []
s_yx_fs = []
for n in res:
    s_fs= fs_from_overridden_package('NdLSCO',n)
    s= fs_from_transport_package('NdLSCO',n)

    diff_diag += [np.abs(s_fs[0,0]-s[0,0])/s[0,0]]
    diff_diag_fs += [np.abs(s_fs[0,0]-s_fs[1,1])/s_fs[0,0]]

    off_diag += [np.abs(s[0,1])] 
    off_diag_fs += [np.abs(s_fs[0,1])]

    s_yz += [s[1,2]]
    s_fs_yz += [s_fs[1,2]]
    s_xz += [s[0,2]]
    s_fs_xz += [s_fs[0,2]]
    

    
    s_xy += [s[0,1]]
    s_yx += [s[1,0]]
    s_xy_fs += [s_fs[0,1]]
    s_yx_fs += [s_fs[1,0]]

# fig1, ax1 = plt.subplots(2,1,figsize = (11,8))
# ax1[0].plot(res,diff_diag,ls= '-',marker = 'D',lw = 2,ms = 6,c='b', label = r'$|\sigma_{0} - \sigma_{fs}|/\sigma_0$')
# ax1[1].plot(res,diff_diag_fs,ls= '-',marker = 'D',lw= 2,ms = 6,c='r', label = r'$|\sigma_{fs}^{xx} - \sigma_{fs}^{yy}|/\sigma_{fs}^{xx}$')
# for ax, label in zip(ax1, [r'$|\sigma_{0}^{xx} - \sigma_{fs}^{xx}|/\sigma_0^{xx}$', r'$|\sigma_{fs}^{xx} - \sigma_{fs}^{yy}|/\sigma_{fs}^{xx}$']):
#     ax.set_ylabel(label)
# ax1[1].set_xlabel("Resolution (nxnxn)")
# for ax in ax1:
#     ax.tick_params(axis='both', which='major', labelsize='small')  # Adjust major ticks
#     ax.tick_params(axis='both', which='minor', labelsize='small')  # Adjust minor ticks if present

# plt.show()

fig2, ax2 = plt.subplots(2,1,figsize = (11,8))
ax2[0].plot(res,off_diag,ls= '-',marker = 'D',lw= 2,ms = 6,c='b')
ax2[1].plot(res,off_diag_fs,ls= '-',marker = 'D',lw= 2,ms = 6,c='r')
for ax, label in zip(ax2, [r'$|\sigma^{xy}_0$|', r'|$\sigma_{fs}^{xy}$|']):
    ax.set_ylabel(label)
    ax.set_yscale('log')
ax2[1].set_xlabel("Resolution (nxnxn)")
for ax in ax2:
    ax.tick_params(axis='both', which='major', labelsize='small')  # Adjust major ticks
    ax.tick_params(axis='both', which='minor', labelsize='small')  # Adjust minor ticks if present

plt.show()

# fig3, ax3 = plt.subplots(2,1,figsize = (11,8))
# ax3[0].plot(res,s_xz,ls= '-',marker = 'D',lw= 2,ms = 6,c='b', label = "original method")
# ax3[0].plot(res,s_fs_xz,ls= '-',marker = 'D',lw= 2,ms = 6,c='r',label = "frac_space")

# ax3[0].plot(res,np.zeros_like(res),ls='--',c='k')

# ax3[1].plot(res,s_yz,ls= '-',marker = 'D',lw= 2,ms = 6,c='b', label = "original method")
# ax3[1].plot(res,s_fs_yz,ls= '-',marker = 'D',lw= 2,ms = 6,c='r',label = "frac_space")
# ax3[1].plot(res,np.zeros_like(res),ls='--',c='k')
# for ax, label in zip(ax3, [r'$|\sigma^{xz}$|', r'|$\sigma^{yz}$|']):
#     ax.set_ylabel(label)
#     # ax.set_yscale('log')
# ax3[1].set_xlabel("Resolution (nxnxn)")
# for ax in ax3:
#     ax.tick_params(axis='both', which='major', labelsize='small')  # Adjust major ticks
#     ax.tick_params(axis='both', which='minor', labelsize='small')  # Adjust minor ticks if present

# plt.show()


## Investigation of sigma_xy = - sigma_yx
# fig1, ax1 = plt.subplots(2,1,figsize = (11,8))
# ax1[0].plot(res,s_xy,ls= '-',marker = 'd',lw = 2,ms = 6,c='b', label = r'$\sigma_0^{xy}$')
# ax1[0].plot(res,s_yx,ls= '-',marker = 's',lw = 2,ms = 6,c='green', label = r'$\sigma_0^{yx}$')

# ax1[0].legend(loc='best',fontsize = 12)

# ax1[1].plot(res,s_xy_fs,ls= '-',marker = 'd',lw= 2,ms = 6,c='r', label = r'$\sigma_{fs}^{xy}$')
# ax1[1].plot(res,s_yx_fs,ls= '-',marker = 's',lw= 2,ms = 6,c='orange', label = r'$\sigma_{fs}^{yx}$')

# ax1[1].legend(loc='best',fontsize = 12)

# for ax, label in zip(ax1, [r'$\sigma$',r'$\sigma$']):
#     ax.set_ylabel(label)

# ax1[1].set_xlabel("Resolution (nxnxn)")

# for ax in ax1:
#     ax.tick_params(axis='both', which='major', labelsize='small')  # Adjust major ticks
#     ax.tick_params(axis='both', which='minor', labelsize='small')  # Adjust minor ticks if present

# plt.show()

## Investigation of sigma_xy = - sigma_yx
fig2, ax2 = plt.subplots(2,1,figsize = (11,8))
ax2[0].plot(res,(np.array(s_xy)+np.array(s_yx))/np.array(s_xy),ls= '-',marker = 'd',lw = 2,ms = 6,c='b', label = r'$(\sigma_0^{xy} + \sigma_0^{yx})/\sigma_0^{xy}$')
ax2[0].plot(res,np.zeros_like(res),ls = '--',lw = 1)


ax2[0].legend(loc='best',fontsize = 12)

ax2[1].plot(res,(np.array(s_xy_fs)+np.array(s_yx_fs))/np.array(s_xy_fs),ls= '-',marker = 'd',lw= 2,ms = 6,c='r', label = r'$(\sigma_{fs}^{xy} + \sigma_{fs}^{yx})/\sigma_0^{xy}$')
ax2[1].plot(res,np.zeros_like(res),ls = '--',lw = 1)

ax2[1].legend(loc='best',fontsize = 12)

for ax, label in zip(ax2, [r'$\sigma$',r'$\sigma$']):
    ax.set_ylabel(label)

ax2[1].set_xlabel("Resolution (nxnxn)")

for ax in ax2:
    ax.tick_params(axis='both', which='major', labelsize='small')  # Adjust major ticks
    ax.tick_params(axis='both', which='minor', labelsize='small')  # Adjust minor ticks if present

plt.show()