from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
from Overrides_for_testing import BandStructure_FractionalSpace
import matplotlib.pyplot as plt
from translation_back_FBZ import print_BZ, translation_to_1stBZ


def fs_from_transport_package(mat):
    if mat == 'NdLSCO':        
        params = {
            "band_name": "Nd-LSCO",
            "a": 3.99,
            "b": 3.99,
            "c": 12.51,
            "energy_scale": 160,
            "band_params":{"mu":-0.82439881, "t": 1, "tp":-0.13642799, "tpp":0.06816836, "tz":0.0614644},
            "res_xy": 100,
            "res_z": 100,
            "N_time": 500,
            "T" : 0,
            "gamma_0": 11.8232, # 12.628 (25), 11.8232 (20), 10.4308 (12), 9.4409 (6)
            "gamma_k": 75.4018, # 65.6884 (25), 75.4018 (20), 74.5853 (12), 77.74 (6)
            "power": 11.5492, # 11.6813 (25), 11.5492 (20), 13.6351 (12), 14.2606
            "cif_file" : ""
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
                       "tz": -0.2,
                       "tzp":-0.25,
                       "tzpp":0.05},
        "res_xy": 50,
        "res_z": 50,
        "gamma_0": 5,
        "gamma_k": 0,
        "power": 12,
        'Bamp' : 100,
        "Btheta" : 0,
        'T' : 0,
        "tight_binding": "- 2*t*(cos(a*kx) + cos(b*ky))" +\
                      "- 4*tp*cos(a*kx)*cos(b*ky)" +\
                      "- 2*tpp*(cos(2*a*kx) + cos(2*b*ky))" +\
                      "- 4*tppp*(cos(2*a*kx)*cos(b*ky) + cos(a*kx)*cos(2*b*ky))" +\
                        "- 2*tz*(cos(a*kx) - cos(b*ky))**2*cos(c*kz/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                     "+ 2*tzp*sin(a*kx/2)*sin(b*ky/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                     "+ 1*tzpp*(sin(2*a*kx) + sin(2*b*ky))*cos(a*kx/2)*cos(b*ky/2)",
        "cif_file" : "", 
        }
    elif mat=='PdCoO2':
        energy_scale = -420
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
        "res_xy": 70,
        "res_z": 40,
        "N_time": 1000,
        "Bamp": 100,
        "gamma_0": 2,
        "gamma_k": 0.,
        "power": 0,
        "T" : 0,
        "tight_binding" : "mu + " + e + " + tz*cos(c*kz)",
        "cif_file" : ""
        }


    ## Create Bandstructure object
    bandObject = BandStructure(**params)
    bandObject.runBandStructure(printDoping=False)
    # bandObject.figDiscretizeFS3D()
    kf = bandObject.kf
    vf = bandObject.vf
    # print("Original transport package finite elements : \n ", bandObject.dkf, " ; total area ", np.sum(bandObject.dkf), "\n")
    

    


    condObject = Conductivity(bandObject, **params)


    ## Precision differential equation solver
    condObject.rtol = 1e-8 # default is 1.49012e-8
    condObject.atol = 1e-8 # default is 1.49012e-8

    condObject.runTransport()
    sigma = condObject.sigma

    return kf, vf, sigma

def fs_from_overridden_package(mat,translate = False):
    if mat == 'NdLSCO':      
        params = {
            "band_name": "Nd-LSCO",
            "a": 3.99,
            "b": 3.99,
            "c": 12.51,
            "energy_scale": 160,
            "band_params":{"mu":-0.82439881, "t": 1, "tp":-0.13642799, "tpp":0.06816836, "tz":0.0614644},
            "res_xy": 100,
            "res_z": 100,
            "N_time": 500,
            "T" : 0,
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
                       "tz": -0.2,
                       "tzp":-0.25,
                       "tzpp":0.05},
        "res_xy": 50,
        "res_z": 50,
        "gamma_0": 5,
        "gamma_k": 0,
        "power": 12,
        'Bamp' : 100,
        "Btheta" : 0,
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
        energy_scale = -420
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
        "res_xy": 70,
        "res_z": 40,
        "N_time": 1000,
        "Bamp": 100,
        "gamma_0": 2,
        "gamma_k": 0.,
        "power": 0,
        "T" : 0,
        "tight_binding" : "mu + " + e + " + tz*cos(c*kz)",
        "cif_file" : "cif_files/CoPdO2_Prim_Cell.cif",
        }

    ## Create Bandstructure object
    bandObject = BandStructure_FractionalSpace(params)
    bandObject.runBandStructure(printDoping=False,translate=translate)
    # bandObject.figDiscretizeFS3D()
    kf = bandObject.kf
    vf = bandObject.vf
    prim = bandObject.prim
    # print("Fractional space package finite elements : \n ", bandObject.dkf, " ; total area ", np.sum(bandObject.dkf), "\n")

    
    condObject = Conductivity(bandObject, **params)
     ## Precision differential equation solver
    condObject.rtol = 1e-8 # default is 1.49012e-8
    condObject.atol = 1e-8 # default is 1.49012e-8
    condObject.runTransport()
    sigma = condObject.sigma

    return prim, kf, vf, sigma
 

kf, vf, sigma = fs_from_transport_package('NdLSCO')
print('Sigma by usual package : \n', sigma, '\n')

prim, kf_rs, vf_rs, sigma_rs = fs_from_overridden_package('NdLSCO',translate=True)
print('Sigma by reciprocal space package : \n', sigma_rs, '\n')
##%%%%%%%%%%%%% Here I want to plot them both in the same space to check if they are the same surfaces %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

def Fig3D(prim,kf,kf_rs, show_kz_plane = False):
    """
    Show Discretized 3D Fermi Surface.
    """
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    if show_kz_plane:
        mask_kz_plane = [(-0.01 < kf[2,i] < 0.01) for i in range(kf.shape[1])]
        kf = kf[:,mask_kz_plane]

        mask_kz_plane = [(-0.01 < kf_rs[2,i] < 0.01) for i in range(kf_rs.shape[1])]
        kf_rs = kf_rs[:,mask_kz_plane]
        ax.view_init(90,-90)
    else:
        print_BZ(ax,prim)

    ax.scatter(kf[0,:], kf[1,:], kf[2,:], color='b', marker='.',s = 0.5 ,alpha = 1,label = 'transport package')
    ax.scatter(kf_rs[0,:], kf_rs[1,:], kf_rs[2,:], color='r', marker='d',s = 0.5 ,alpha = 1,label = 'overridden package')
    
    
    ax.set_xlim(-0.75,0.75)
    ax.set_ylim(-0.75,0.75)
    ax.set_zlim(-0.75,0.75)

    plt.show()

Fig3D(prim, kf,kf_rs,show_kz_plane=True)
#%%%%%%%%%%%%%%% Surface of NCCO seems to be the same, while the surface of NdLSCO seems to be fucked up for some reason %%%%%%%%%%%%%%%%%%%%%%%%%%%5%

# Here to investigate the velocities
# fig = plt.figure()
# ax = fig.add_subplot(111, projection='3d')

# # mask = [(1>= kf[0,i] >= 0) and (1>= kf[1,i] >= 0) and (1>= kf[2,i] >= 0) for i in range(kf.shape[1])]
# mask_kz_plane = [(-0.001 < kf[2,i] < 0.001) for i in range(kf.shape[1])]


# kf = kf[:,mask_kz_plane]
# vf = vf[:,mask_kz_plane]
# # mask = [(1>= kf_rs[0,i] >= 0) and (1>= kf_rs[1,i] >= 0) and (1>= kf_rs[2,i] >= 0) for i in range(kf_rs.shape[1])]
# mask_kz_plane = [(-0.001 < kf_rs[2,i] < 0.001) for i in range(kf_rs.shape[1])]

# kf_rs = kf_rs[:,mask_kz_plane]
# vf_rs = vf_rs[:,mask_kz_plane]

# ax.scatter(kf[0,:], kf[1,:], kf[2,:], color='b', marker='.',s = 0.5 ,alpha = 0.2,label = 'transport package')
# # ax.quiver(kf[0,:], kf[1,:], kf[2,:], vf[0,:], vf[1,:], vf[2,:], color = 'k',length=0.1, normalize=True)


# ax.scatter(kf_rs[0,:], kf_rs[1,:], kf_rs[2,:], color='r', marker='.',s = 1 ,alpha = 0.7,label = 'overridden package')
# # ax.quiver(kf_rs[0,:], kf_rs[1,:], kf_rs[2,:], vf_rs[0,:], vf_rs[1,:], vf_rs[2,:], color = 'r',length=0.2, alpha = 0.3,normalize=True)
# plt.show()

