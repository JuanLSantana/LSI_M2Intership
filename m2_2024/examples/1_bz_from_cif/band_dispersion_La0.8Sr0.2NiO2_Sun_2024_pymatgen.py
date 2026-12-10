import numpy as np
from numpy import pi
import matplotlib as mpl
import matplotlib.pyplot as plt
from cuprates_transport.bandstructure import BandStructure
import os
from pymatgen.core.structure import Structure
from pymatgen.symmetry.bandstructure import HighSymmKpath


cif_file = "NdNiO2.cif"

def create_BZ_path(a, b, c, path = ['G','X','M','G','Z','R','A','Z'],resolution=1000):
    """
    Creates k path through first BZ for tetragonal first Brillouin Zone for NdNiO2
    Default: Gamma => X => M => Gamma => Z => R => A => Z
    """

    ## OLD : Hard coded
    k0 = []
    points_dict = {'G':[0,0,0],
                    'X':[0,pi/b,0],
                    'M':[pi/a,pi/b,0],
                    'Z':[0,0,pi/c],
                    'R':[0,pi/b,pi/c],
                    'A':[pi/a,pi/b,pi/c]}
    for i in range(len(path)-1):
        k0.append(np.array(points_dict[path[i]]))
        k1 = np.linspace(points_dict[path[i]],points_dict[path[i+1]],1000,endpoint=False)[1:]
        k0.append(k1)
    k0.append(points_dict[path[-1]])
    k = np.vstack(k0)

    ## NEW: Pymatgen
    # Generate the k-point path
    # Read the structure from CIF file
    structure = Structure.from_file(cif_file)
    kpath = HighSymmKpath(structure)
    kpoints, labels = kpath.get_kpoints(line_density=1000)
    kpoints = np.vstack(kpoints)
    print(labels)
    return k, kpoints, labels



def fig_bands(bandObject_list):

    ## Plotting >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
    mpl.rcdefaults()
    mpl.rcParams['font.size'] = 24. # change the size of the font in every figure
    mpl.rcParams['font.family'] = 'Arial' # font Arial in every figure
    mpl.rcParams['axes.labelsize'] = 24.
    mpl.rcParams['xtick.labelsize'] = 24
    mpl.rcParams['ytick.labelsize'] = 24
    mpl.rcParams['xtick.direction'] = "in"
    mpl.rcParams['ytick.direction'] = "in"
    mpl.rcParams['xtick.top'] = True
    mpl.rcParams['ytick.right'] = True
    mpl.rcParams['xtick.major.width'] = 0.6
    mpl.rcParams['ytick.major.width'] = 0.6
    mpl.rcParams['axes.linewidth'] = 0.6 # thickness of the axes lines
    mpl.rcParams['pdf.fonttype'] = 3  # Output Type 3 (Type3) or Type 42 (TrueType), TrueType allows
                                        # editing the text in illustrator
    #>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    ## Create figure
    fig, axes = plt.subplots(1, 1, figsize = (9.2, 5.6)) # (1,1) means one plot, and figsize is w x h in inch of figure
    fig.subplots_adjust(left = 0.18, right = 0.82, bottom = 0.18, top = 0.95) # adjust the box of axes regarding the figure size

    ## Vertical lines for the FBZ
    points = [0,1000,2000,3000,4000,5000,6000,7000]
    for i in points:
        axes.axvline(i,ls='--',color="k",lw='0.5')

    ## Plot bands
    for bandObject in bandObject_list:
        k, kpoints, labels = create_BZ_path(bandObject.a, bandObject.b, bandObject.c) # array of k points [:,(x=0,y=1,z=2)]
        disp = bandObject.epsilon_func(k[:,0],k[:,1],k[:,2],*bandObject.bandParameters()) # dispersion evaluated along BZ path
        disp2 = bandObject.epsilon_func(kpoints[:,0],kpoints[:,1],kpoints[:,2],*bandObject.bandParameters()) # dispersion evaluated along BZ path
        axes.plot(np.linspace(0,disp.size,disp.size),disp*1e-3, label=bandObject.band_name, lw = 3) #plot dispersion
        axes.plot(np.linspace(0,disp2.size,disp2.size),disp2*1e-3, label=bandObject.band_name, lw = 3) #plot dispersion


    axes.legend(loc = 0, fontsize = 12, frameon = False, numpoints=1, markerscale = 1, handletextpad=0.5)

    axes.set_xticks(points)
    axes.set_xticklabels(['$\Gamma$','X','M','$\Gamma$','Z','R','A','Z'])
    axes.axhline(0, color='k', lw='0.6')
    axes.set_ylabel("$E-E_F$ ( eV )") # shows the scale of the energy axis
    ### ===== ----------------- ===== ###
    plt.show()
    return fig



## Sun et al. arXiv:2403.07344 [cond-mat] >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
t1 = -0.384  # eV
t2 = 0.053  # eV
t3 = -0.057  # eV
Eds  = 1.077  # eV
t4 = 0.004  # eV
t5 = -0.126 # eV
t6 = -0.050 # eV
t7 = -0.199 # eV
t8 = 0.077 # eV
t9 = 0.088  # eV
t10 = 0.028  # eV

params_1 = {
    "band_name": "Ni d_x^2-y^2",
    "a": 3.962,
    "b": 3.962,
    "c": 3.268,
    "energy_scale": t1*1e3, # meV
    "band_params":{"mu": -1.4375, "t1": t1/t1, "t2":t2/t1, "t3":t3/t1, "Eds":Eds/t1, "t4":t4/t1, "t5":t5/t1,"t6":t6/t1,"t7":t7/t1,"t8":t8/t1,"t9":t9/t1,"t10":t10/t1},
    "res_xy": 50,
    "res_z": 20,
    "tight_binding": "mu + Eds/2 + t1*(cos(a*kx) + cos(b*ky)) + 2*t2*cos(a*kx)*cos(b*ky) + t3*(cos(2*a*kx) + cos(2*b*ky)) + t4*(cos(a*kx) + cos(b*ky)) + t5*cos(c*kz) + 2*t6*cos(a*kx)*cos(b*ky) + 2*t7*(cos(a*kx) + cos(b*ky))*cos(c*kz) + 4*t8*cos(a*kx)*cos(b*ky)*cos(c*kz) - sqrt(8*(2*t10*(cos(2*a*kx) - cos(2*b*ky)) + 2*t9*(cos(a*kx) - cos(b*ky)))**2*(cos(c*kz) + 1) + (-Eds + 2*t1*(cos(a*kx) + cos(b*ky)) + 4*t2*cos(a*kx)*cos(b*ky) + 2*t3*(cos(2*a*kx) + cos(2*b*ky)) - 2*t4*(cos(a*kx) + cos(b*ky)) - 2*t5*cos(c*kz) - 4*t6*cos(a*kx)*cos(b*ky) - 4*t7*(cos(a*kx) + cos(b*ky))*cos(c*kz) - 8*t8*cos(a*kx)*cos(b*ky)*cos(c*kz))**2)/2",
}

params_2 = {
    "band_name": "La d_z^2",
    "a": 3.962,
    "b": 3.962,
    "c": 3.268,
    "energy_scale": t1*1e3, # meV
    "band_params":{"mu": -1.4375, "t1": t1/t1, "t2":t2/t1, "t3":t3/t1, "Eds":Eds/t1, "t4":t4/t1, "t5":t5/t1,"t6":t6/t1,"t7":t7/t1,"t8":t8/t1,"t9":t9/t1,"t10":t10/t1},
    "res_xy": 50,
    "res_z": 20,
    "tight_binding": "mu + Eds/2 + t1*(cos(a*kx) + cos(b*ky)) + 2*t2*cos(a*kx)*cos(b*ky) + t3*(cos(2*a*kx) + cos(2*b*ky)) + t4*(cos(a*kx) + cos(b*ky)) + t5*cos(c*kz) + 2*t6*cos(a*kx)*cos(b*ky) + 2*t7*(cos(a*kx) + cos(b*ky))*cos(c*kz) + 4*t8*cos(a*kx)*cos(b*ky)*cos(c*kz) + sqrt(8*(2*t10*(cos(2*a*kx) - cos(2*b*ky)) + 2*t9*(cos(a*kx) - cos(b*ky)))**2*(cos(c*kz) + 1) + (-Eds + 2*t1*(cos(a*kx) + cos(b*ky)) + 4*t2*cos(a*kx)*cos(b*ky) + 2*t3*(cos(2*a*kx) + cos(2*b*ky)) - 2*t4*(cos(a*kx) + cos(b*ky)) - 2*t5*cos(c*kz) - 4*t6*cos(a*kx)*cos(b*ky) - 4*t7*(cos(a*kx) + cos(b*ky))*cos(c*kz) - 8*t8*cos(a*kx)*cos(b*ky)*cos(c*kz))**2)/2",
}


bandObject_1 = BandStructure(**params_1)
bandObject_2 = BandStructure(**params_2)

fig = fig_bands([bandObject_1])

## Save figure
script_name = os.path.basename(__file__)
figurename = script_name[0:-3] + ".pdf"

fig.savefig(figurename, bbox_inches = "tight")
plt.close()

# ## Fermi surface (only the first band crosses the Fermi level)
# bandObject_1.runBandStructure()
# bandObject_1.figDiscretizeFS3D()