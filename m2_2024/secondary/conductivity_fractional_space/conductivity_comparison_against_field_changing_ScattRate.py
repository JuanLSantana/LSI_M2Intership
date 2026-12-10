import numpy as np
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
from cuprates_transport.Overrides_for_testing import BandStructure_FractionalSpace
import matplotlib.pyplot as plt
from cuprates_transport.translation_back_FBZ import print_BZ


def fs_from_transport_package(mat, b = 1):
    global res
    global g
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
        #     "Bamp": b,
        #     "gamma_0": 15,
        #     "gamma_k": 75,
        #     "power": 12,
        #     "T" : 0,
        #     "cif_file" : ""
        #     }    
        # 
        ## By Gaël,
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
            "Bamp": b,
            "gamma_0": g,# ORIGINAL: 11.8232, 
            "gamma_k": 75.4018, 
            "power": 11.5492, 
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
        "gamma_0": g,
        "gamma_k": 0,
        "power": 12,
        'Bamp' :b,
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
        "Bamp": b,
        "gamma_0": g,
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
    ## Precision differential equation solver
    condObject.rtol = 1e-8 # default is 1.49012e-8
    condObject.atol = 1e-8 # default is 1.49012e-8

    condObject.runTransport()
    sigma = condObject.sigma

    return sigma

def fs_from_overridden_package(mat, b = 1):
    global res
    global g
    if mat == 'NdLSCO':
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
            "Bamp": b,
            "gamma_0": g,# ORGINAL : 11.8232, 
            "gamma_k": 75.4018, 
            "power": 11.5492, 
            'cif_file' : "Mapping_to_cube_and_back_approach/Comparison_with_direct_rectangular_meshgrid/LaNdCuO4.cif"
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
        "gamma_0": g,
        "gamma_k": 0,
        "power": 12,
        'Bamp' :b,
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
        "Bamp": b,
        "gamma_0": g,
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
        ## Precision differential equation solver
    condObject.rtol = 1e-8 # default is 1.49012e-8
    condObject.atol = 1e-8 # default is 1.49012e-8
    condObject.runTransport()
    sigma = condObject.sigma

    return sigma

res = 50
# field = [n for n in np.linspace(0.001,120,20)] # High fields
field = [n for n in np.logspace(-3,0,12)] #Low field investigation

g = 1


Off_diag = []
Off_diag_fs = []
S_yz = []
S_fs_yz = []
S_xz = []
S_fs_xz = []


G = []
for d in range(3):
    off_diag = []
    off_diag_fs = []
    s_yz = []
    s_fs_yz = []
    s_xz = []
    s_fs_xz = []

    G += [g]
    i = 1
    print("\n Gamma_0 : ", g, "\n")
    for n in field:
        print(str(i) + '.- ')
        s_fs= fs_from_overridden_package('NdLSCO',n)
        s= fs_from_transport_package('NdLSCO',n)

        off_diag += [s[0,1]] 
        off_diag_fs += [s_fs[0,1]]

        s_yz += [s[1,2]]
        s_fs_yz += [s_fs[1,2]]
        s_xz += [s[0,2]]
        s_fs_xz += [s_fs[0,2]]
        i += 1
    
    Off_diag += [off_diag]
    Off_diag_fs += [off_diag_fs]
    S_yz += [s_yz]
    S_fs_yz += [s_fs_yz]
    S_xz += [s_xz]
    S_fs_xz += [s_fs_xz]
    g = g*5
    
    
    




for j,g_0 in enumerate(G):
    print("\n Average difference between both curves * gamma_0 : ", np.mean((np.array(Off_diag[j]) + 1e6)-(np.array(Off_diag_fs[j]) + 1e6))*g_0, "; for gamma_0 : ", g_0,"\n")
    print("\n Average relative difference between both curves * gamma_0 : ", g_0*np.mean(((np.array(Off_diag[j]) + 1e6)-(np.array(Off_diag_fs[j]) + 1e6))/np.array(Off_diag[j])), "%; for gamma_0 : ", g_0,"\n")

    fig2, ax2 = plt.subplots(2,1,figsize = (11,8))
    ax2[0].plot(field,Off_diag[j],ls= '-',marker = 'D',lw= 2,ms = 6,c='b', label = 'original method')
    ax2[0].plot(field,Off_diag_fs[j],ls= '-',marker = 'D',lw= 2,ms = 6,c='r', label = 'frac_space method')
    ax2[0].text(0.8,0.1,r'$\gamma_0$ : ' + str(g_0) + "\n Resolution : " + str(res),transform=ax2[0].transAxes, fontsize=14,verticalalignment='bottom')

    ax2[1].set_xlabel("B (T)")
    ax2[1].plot(field,S_xz[j],ls= '-',marker = 'D',lw= 2,ms = 6,c='b', label = r"$\sigma_0^{xz}$")
    ax2[1].plot(field,S_fs_xz[j],ls= '-',marker = 'D',lw= 2,ms = 6,c='r',label = r"$\sigma_{fs}^{xz}$")

    ax2[0].plot(field,np.zeros_like(field),ls='--',c='k')
    ax2[1].plot(field,np.zeros_like(field),ls='--',c='k')

    ax2[1].plot(field,S_yz[j],ls= '-',marker = 'o',lw= 2,ms = 6,c='navy', label = r"$\sigma_0^{yz}$")
    ax2[1].plot(field,S_fs_yz[j],ls= '-',marker = 'o',lw= 2,ms = 6,c='crimson',label = r"$\sigma_{fs}^{yz}$")

    ax2[1].set_xscale('log')
    # ax2[1].set_yscale('log')
    ax2[0].set_xscale('log')
    # ax2[0].set_yscale('log')
    for ax, label in zip(ax2, [r'$\sigma^{xy}$', r'']):
        ax.set_ylabel(label)
        # ax.set_yscale('log')

    # plt.text(2, 20, 'Resolution : ' + str(res), fontsize=12, bbox=dict(facecolor='white', alpha=0.5))
    for ax in ax2:
        ax.tick_params(axis='both', which='major', labelsize='small')  # Adjust major ticks
        ax.tick_params(axis='both', which='minor', labelsize='small')  # Adjust minor ticks if present
    plt.legend(loc='best',fontsize = 14)

    plt.show()