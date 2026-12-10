import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
# from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
# from scipy.optimize import curve_fit
import matplotlib as mpl

import scipy as sp
import math as mth
import runpy
# from pymatgen.core import Structure
# from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
# from pymatgen.symmetry.kpath import KPathSeek
# from cuprates_transport.admr import ADMR

from skimage import measure

# Dispersion from TB, Kawamoto et. a. 2023, ARPES
e = "t*(2*cos(sqrt(3)/2*a*kx)*cos(1/2*b*ky) + cos(b*ky)) + tp*(2*cos(sqrt(3)/2*a*kx)*cos(3/2*b*ky) + cos(sqrt(3)*a*kx)) + tz"

## e_0 = 0.4eV, t = -0.789eV, tp = 0.192eV
energy_scale = -789
params = {
    "band_name": "Try_out",
    "a": 2.86,
    "b": 2.86,
    "c": 17.87,
    "energy_scale":energy_scale,#-476.83964665736966,
    "band_params":{
                    # "mu" : 0.75, #"mu":-0.35,
                    "t" : 1 ,   #'t' : 1.0 ,
                    "tp" : 0.192/(energy_scale*1e-3),    #'tp' : -0.044344122151911115 ,
                    "mu" : 0.4/(energy_scale*1e-3),    #'tpp' : -0.1325595408156171 ,
                    "tz" : 0.001
    },
    "resolution" : [10,10,10],
    "N_time": 1000,
    "band_model" :  "mu + " + e,
    "cif_file" : "Code\CoPdO2_Prim_Cell.cif"
}
bandObject = BandStructure(**params)
### Developed by me for the Nickelates, should be of general use:
def normalize_and_scale_to_integers(arr):
    """
    ### This function normalizes the array and scales it to integers,
    ### so that the array can be used as the number of points composing 
    ### the segments that join the symmetry points in the k-path function.
    ### To have the smallest error possible, we will search for the optimal scaling factor
    ### that makes every element as cose as an integer possible
    """

    # Step 1: Normalize the array
    max_val = np.max(arr)
    normalized_arr = arr / max_val
    if len(normalized_arr) == 1:
        scale = 100
        return normalized_arr * scale, scale
    # Step 2: Find the optimal scaling factor
    # Let's search for a scale factor between 1 and 1000 for simplicity
    best_scale = 100
    best_score = float('inf')
    
    for scale in range(100, 2000):
        scaled_arr = normalized_arr * scale
        score = np.sum(np.abs(scaled_arr - np.round(scaled_arr)))
        
        if score < best_score:
            best_score = score
            best_scale = scale
    
    # Step 3: Scale the array with the optimal scale factor
    final_scaled_arr = normalized_arr * best_scale
    
    return final_scaled_arr, best_scale
def kpath(symm_points):
    """
    
    ### Generation of the k-path for the band diagram
    ## Input:
    ##      symm_points: dictionary with the symmetry points, keys are names and vaalue are the coordinates in reciprocal space
    ## Output:
    ##      kx, ky, kz: arrays with the coordinates of the k-path
    ##      Symm_distances: array with the distances between the symmetry points, used later for plotting
    ##      s: array to plot the band diagram, following the k-path and respecting the distances between the symmetry points
    """
    
    kx = []
    ky = []
    kz = []
    s = [0]
    SymmKeys = np.array(list(symm_points.keys()))
    print("Symmetry points : ", SymmKeys)
    # Initialize an array to store the distances
    Symm_distances = np.zeros(len(SymmKeys) - 1)
    
    # Iterate through the symm points and calculate the distances between them
    for i in range(len(SymmKeys) - 1):
        vec1 = np.array(symm_points[SymmKeys[i]])
        vec2 = np.array(symm_points[SymmKeys[i + 1]])
        Symm_distances[i] = np.linalg.norm(vec1 - vec2)

    N_points_btween_sym_points, _ = normalize_and_scale_to_integers(Symm_distances)
    print("Distances between symmetry points : ", Symm_distances)
    print("N of points bewtween segments : ", N_points_btween_sym_points)
    
    for i in range(len(SymmKeys)-1):
        # Generation of the k-path
        kx = np.append(kx, np.linspace(symm_points[SymmKeys[i]][0], symm_points[SymmKeys[i+1]][0], int(N_points_btween_sym_points[i])))
        ky = np.append(ky, np.linspace(symm_points[SymmKeys[i]][1], symm_points[SymmKeys[i+1]][1], int(N_points_btween_sym_points[i])))
        kz = np.append(kz, np.linspace(symm_points[SymmKeys[i]][2], symm_points[SymmKeys[i+1]][2], int(N_points_btween_sym_points[i])))

        s = np.append(s, np.linspace(s[-1], s[-1] + Symm_distances[i], int(N_points_btween_sym_points[i])))
        
    s = s[1:]
    
    return kx, ky, kz, Symm_distances, s
def Dispersion_Band(params, symm_points,ax):
    ## Calculate the band structure from the bandObject class and plots it. Possibility to add more bands by defining fig, ax = subplots() before calling the function and calling the function multiple times while changing the dispersion.

    bandObj = BandStructure(**params)

    kx, ky ,kz, Symm_dist, s = kpath(symm_points)

    e = bandObj.energy_func(kx, ky, kz)

    print(bandObj.bandParameters())

    
    l = ax.plot(s,e)
    l_zero = ax.plot(s,np.zeros_like(e))
    tick_pos = [0]
    for i in range(len(Symm_dist)):
        tick_pos.append(tick_pos[-1] + Symm_dist[i])
    
    # Customizing tick positions and labels
    ax.set_xticks(tick_pos)
    ax.set_xticklabels(list(symm_points.keys()))
    ax.set_ylabel(r"$\epsilon_k - \mu$")
    plt.setp(l,ls = "-",lw = 3)
    plt.setp(l_zero,ls ="--",c="k",lw = 1)
    # ax.legend(fontsize=12)
    
    
    return e


# Load the structure from a CIF file
# cif_file = "Code\CoPdO2_Prim_Cell.cif"
# structure = Structure.from_file(cif_file)

# # Analyze the structure to find the space group
# analyzer = SpacegroupAnalyzer(structure)
# # k_path = KPathSeek(analyzer.get_primitive_standard_structure())
# prim = analyzer.get_primitive_standard_structure()
# RL_basis = prim.lattice.reciprocal_lattice.matrix


# k_path = KPathSeek(prim)

# kpoints = k_path.kpath['kpoints']

# sym_p = {
#     r'$\Gamma$' : kpoints['GAMMA'],
#     'K' : np.dot(RL_basis.T,np.array(kpoints['L'])),
#     'M' : np.dot(RL_basis.T,np.array(kpoints['H_0'])),
#     r'$\Gamma_1$' : kpoints['GAMMA'],
# }

# sym_p = {
#     r'$\Gamma$' : [0,0,0],
#         "X" :  [np.pi / params["a"], 0, 0],
#         "M" :  [np.pi / params["a"], np.pi / params["b"], 0],
#         r" $\Gamma$ " :  [0, 0, 0],
# }


sym_p = {
    r'$ \Gamma$': [0,0,0],
    r'K': [4/3*np.pi/params["a"],0,0],
    r'M': [np.pi/params["a"],np.pi/params["a"]*1/np.sqrt(3),0],
    r'$\Gamma_2$': [0,0,0]
}

fig,ax = plt.subplots()
Dispersion_Band(params,sym_p,ax)
plt.grid()
plt.show()




# # # # ## Discretize Fermi surface
# bandObject.runBandStructure(printDoping=False)
# bandObject.figDiscretizeFS2D(kz=0 ,Visualize_Velocity=False)
# bandObject.figDiscretizeFS2D(SaveFigure=True)