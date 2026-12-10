import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import matplotlib as mpl
from cuprates_transport.bandstructure_plotting import figDiscretizeFS3D, figDiscretizeFS2D, figMultipleFS2D
import math as mth
import runpy
from cuprates_transport.admr import ADMR

from skimage import measure
import plotly.graph_objects as go
import plotly.io as pio
pio.renderers.default = 'browser'

import multiprocessing
import time
import pickle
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
e_xy_3nn = "tpp" #*(cos(2*a*ky) + cos(sqrt(3)*a*kx - a*ky) + cos(-sqrt(3)*a*kx - a*ky))"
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


#"tz"    :     0.11240713501385173, "tzp"    :     -0.04840380680881902
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~44
# Dispersion from TB, Kawamoto et. a. 2023, ARPES
e = "t*(2*cos(sqrt(3)/2*a*kx)*cos(1/2*b*ky) + cos(b*ky)) + tp*(2*cos(sqrt(3)/2*a*kx)*cos(3/2*b*ky) + cos(sqrt(3)*a*kx)) + tpp"

## e_0 = 0.4eV, t = -0.789eV, tp = 0.192eV
energy_scale = -789
params = {
    "band_name": "Try_out",
    "a": 2.86,
    "b": 2.86,
    "c": 17.87,
    "energy_scale":energy_scale,#-476.83964665736966,
    "band_params":{
                    "mu" : -0.0, #"mu":-0.35,
                    "t" : 1 ,   #'t' : 1.0 ,
                    "tp" : 0.192/(energy_scale*1e-3),    #'tp' : -0.044344122151911115 ,
                    "tpp" : 0.4/(energy_scale*1e-3),    #'tpp' : -0.1325595408156171 ,
                    # 'tppp' : 0,#0.0020714352142975996 ,
                    'tz' : 0.01,
                    # 'tzp' : -0. ,
                        #'t_f' : -0.0 ,
                        #'t_fp' : -0.0 ,
                        #'tzpp' : -0.0 ,
                        #'tz_f' : -0.0 ,
                        #'tz_fp' : -0.0 ,
                        #'tz_fpp' : -0.0 , 
    },
#{ "mu":+0.6, "t":  1.0, "tp" :     -0.12369692810388824, "tpp"    :     -0.22083234383169761, "tppp"    :     0.029789285052042, "tz"    :     0.0, "tzp"    :     -0.0, "t_f": 0.0,"t_fp" : 0, "tzpp":0.01/0.42, "tz_f":0.00, "tz_fp":0.0, "tz_fpp":0.},
    "res_xy": 70,
    "res_z": 40,
    "N_time": 1000,
    "Bamp": 41.5,
    "gamma_0": 2,
    "gamma_k": 0.,
    "power": 0,
    "T" : 0,
    "tight_binding" : "mu + " + e + " + tz*cos(c*kz)", #+ "+" + e_z_nn,# + " + " + e_xy_4nn,
    # "e_z" :  e_z_nn,# + " + " + e_z_2nn,
    "cif_file" : "Code\CoPdO2_Prim_Cell.cif",
    "Btheta_min": 60,
    "Btheta_max": 220,
    "Btheta_step": 0.5,
    "Bphi_array" : [0] 
}


## Create Bandstructure object
bandObject = BandStructure(**params)

# # # ## Discretize Fermi surface
bandObject.runBandStructure(printDoping=False)
# # bandObject.figDiscretizeFS2D(kz=0 ,Visualize_Velocity=False)
# bandObject.figMultipleFS2D()
# bandObject.figDiscretizeFS3D(show_veloticites=False,Tight_to_1BZ = False)
# bandObject.VisualizeBandDiagram()


def dispersion_grid(res_x=500, res_y=500, res_z=11):
        
        ## Cubic for the moment
    global bandObject
    kx_a = np.linspace(-pi / bandObject.a, pi / bandObject.a, res_x)
    ky_a = np.linspace(-pi / bandObject.b, pi / bandObject.b, res_y)
    kz_a = np.linspace(2*-pi / bandObject.c, 2*pi / bandObject.c, res_z)
    kxx, kyy, kzz = np.meshgrid(kx_a, ky_a, kz_a, indexing='ij')
    e_3D = bandObject.e_3D_func(kxx, kyy, kzz)
    return e_3D, kxx, kyy, kzz, kx_a, ky_a, kz_a

# fig, ax = plt.subplots(figsize=(8,8))
# ax.set_ylabel(r"$(\epsilon_k-\mu)/t$")

def VisualizeBandDiagram(bandObject, change = "t",color  ="r"):

    # Very poor version just for quick checks, revise later
    
    # kx = np.hstack((np.linspace(0,np.pi/bandObject.a,100), np.linspace(np.pi/bandObject.a,np.pi/bandObject.a*np.cos(30)**2,50), np.linspace(np.pi/bandObject.a*np.cos(30)**2,0,100)))
    # ky = np.hstack((np.zeros(100), np.linspace(0,np.pi/bandObject.a*np.sin(30)*np.cos(30),50), np.linspace(np.pi/bandObject.a*np.sin(30)*np.cos(30),0,100)))
    kx = np.hstack((np.linspace(0,4/3*np.pi/bandObject.a,100), np.linspace(4/3*np.pi/bandObject.a,np.pi/bandObject.a,50), np.linspace(np.pi/bandObject.a,0,60)))
    ky = np.hstack((np.zeros(100), np.linspace(0,np.pi/bandObject.a*1/np.sqrt(3),50), np.linspace(np.pi/bandObject.a*1/np.sqrt(3),0,60)))
    s = np.arange(0,len(kx),1)
    kz = np.zeros_like(s)

    e = bandObject.e_3D_func(kx,ky,kz)/bandObject.energy_scale

    l = ax.plot(s,e,c=color,label = str(params["band_params"][change]) + "t")
    lmu = ax.plot(s,np.zeros_like(s))


    symmetry_points = {
    r'$ \Gamma$': 0,
    r'K': 100,
    r'M': 152,
    r'$\Gamma$': len(s)
    }

    # Customizing tick positions and labels
    ax.set_xticks(list(symmetry_points.values()))
    ax.set_xticklabels(list(symmetry_points.keys()))

    plt.legend(fontsize=12)
    plt.draw()
    plt.setp(l,ls = "-",lw = 3)
    # plt.setp(lmu,ls = "--",lw = 1,c = "r")
    # plt.grid()
    # plt.show()

def Plotly3D_Visualization(vertices, faces):
    # x, y, z = np.ogrid[-1:1:30j, -1:1:30j, -1:1:30j]
    # data = x**2 + y**2 + z**2
    
    # # Apply the marching cubes algorithm to the scalar field data
    # vertices, faces, normals, _ = measure.marching_cubes(e, level=0.8)
    # Create a mesh object
    mesh = go.Mesh3d(
        x=vertices[:, 0],
        y=vertices[:, 1],
        z=vertices[:, 2],
        i=faces[:, 0],
        j=faces[:, 1],
        k=faces[:, 2],
        opacity=0.5,
        color='cyan'
        )

    # Define the layout and add the mesh object
    fig = go.Figure(data=[mesh])
    fig.update_layout(
        scene=dict(
            xaxis=dict(showgrid=False, showticklabels=False, zeroline=False),
            yaxis=dict(showgrid=False, showticklabels=False, zeroline=False),
            zaxis=dict(showgrid=False, showticklabels=False, zeroline=False)
        ),
        margin=dict(l=0, r=0, b=0, t=0)
    )

    # Show the plot
    fig.show()
    # fig.write_html('Tryout.html')

# VisualizeBandDiagram()
march_square = False


##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ Marching Algorithms
def marching_cube( epsilon=0, FigVisualize=False,VelocityVisualize = False):
    """
    Marching cube algorithm used to discretize the Fermi surface
    It returns: - kf with dimensions (xyz, position on FS)
                - dkf with dimensions (position on FS)
    """
    global bandObject
    # Generate a uniform meshgrid
    e_3D, kxx, kyy, kzz, kx_a, ky_a, kz_a = dispersion_grid(params["res_xy"],
        params["res_xy"], params["res_z"])
    print("Scalar field : ", e_3D)
    print("k points : [",kx_a,",",ky_a,",",kz_a,"]" )
    print("3D meshgrid : [",kxx,",",kyy,",",kzz,"]" )
    # Use marching cubes to discritize the Fermi surface
    verts, faces, _, _ = measure.marching_cubes(e_3D,
            level=epsilon, spacing=(kx_a[1]-kx_a[0],
                                    ky_a[1]-ky_a[0],
                                    kz_a[1]-kz_a[0]),
                                    method='lewiner')
                                #---- Shape of verts is: (N_verts, 3)
                                #---- Shape of faces is: (N_faces, 3)
                                #---- Shape of triangles is: (N_faces, 3, 3)
                                #---- Shape of sides is: (N_faces, 2, 3)
                                #---- Shape of normal_vecs is: (N_faces, 3)
                                #---- Shape of areas is: (N_faces)
    # Recenter the Fermi surface after Marching Cube in the center of the BZ
    verts[:,0] = verts[:,0] - kx_a[-1]
    verts[:,1] = verts[:,1] - ky_a[-1]
    verts[:,2] = verts[:,2] - kz_a[-1]
    triangles = verts[faces]
    # Calculate areas
    sides = np.diff(triangles, axis=-2)
    # vectors that represent the sides of the triangles
    normal_vecs = np.cross(sides[...,0,:], sides[...,1,:])
    # cross product of two vectors
    # of the faces to calculate the areas of the triangles
    areas = np.linalg.norm(normal_vecs, axis=-1)/2
    # calculate the area of the triangles
    # by taking the norm of the cross product vector and divide by 2

    # Compute weight of each kf in surface integral
    dkf = np.zeros(len(verts))
    verts_repeated = faces.flatten() # shape is (3*N_faces)
    weights = np.repeat(areas/3, 3)  #1/3 for the volume of an irregular triangular prism
    dkf += np.bincount(verts_repeated, weights)
    kf = verts.transpose()
    vz = bandObject.v_3D_func(verts[:,0], verts[:,1], verts[:,2])[2]
    surface = go.Mesh3d(
        x=verts[:, 0]/(pi / params["a"]),
        y=verts[:, 1]/(pi / params["b"]),
        z=verts[:, 2]/(pi / params["c"]),
        i=faces[:, 0],
        j=faces[:, 1],
        k=faces[:, 2],
        intensity=vz,
        colorscale='Plasma',  # You can choose other colormaps here
        colorbar=dict()
        )

    if FigVisualize == True:
        fig = go.Figure(data=[surface])
        fig.update_layout(
            scene=dict(
                xaxis=dict(showgrid=False, showticklabels=False, zeroline=False),
                yaxis=dict(showgrid=False, showticklabels=False, zeroline=False),
                zaxis=dict(showgrid=False, showticklabels=False, zeroline=False)
            ),
            margin=dict(l=0, r=0, b=0, t=0)
        )
        fig.show()
        
    if VelocityVisualize ==  True:
        # Plotly3D_Visualization(verts, faces)
        layout = go.Layout(
        title=r'$v_z$ on Fermi Surface',
        scene=dict(
            xaxis_title=r'$k_x$',
            yaxis_title=r'$k_y$',
            zaxis_title=r'$k_z$'
            )
        )

        fig = go.Figure(data=[surface], layout=layout)
        fig.show()
    return kf, dkf



def marching_square(epsilon=0, FigVisualize =False):
    """
    Marching square algorithm used to discretize the Fermi surface per slices
    It returns: - kf with dimensions (xyz, position on FS)
                - dkf with dimensions (position on FS)
    """
    # Initialize kx and ky arrays
    # res_xy_rough: make denser rough meshgrid to interpolate after
    if bandObject.a == bandObject.b:  # tetragonal case
        kx_a = np.linspace(0, np.pi / bandObject.a, bandObject.res_xy_rough)
        ky_a = np.linspace(0, np.pi / bandObject.b, bandObject.res_xy_rough)
    else:  # orthorhombic
        kx_a = np.linspace(-np.pi / bandObject.a, np.pi / bandObject.a, 2*bandObject.res_xy_rough)
        ky_a = np.linspace(-np.pi / bandObject.b, np.pi / bandObject.b, 2*bandObject.res_xy_rough)
    # Initialize kz array
    kz_a = np.linspace(- np.pi / bandObject.c, np.pi / bandObject.c, bandObject.res_z)
    dkz = kz_a[1] - kz_a[0]  # integrand along z, in A^-1
    # Meshgrid for kx and ky
    kxx, kyy = np.meshgrid(kx_a, ky_a, indexing='ij')
    # Loop over the kz array
    for j, kz in enumerate(kz_a):
        contours = measure.find_contours(bandObject.e_3D_func(kxx, kyy, kz), epsilon)
        number_of_points_per_kz = 0
        ## Loop over the different pieces of Fermi surfaces
        for i, contour in enumerate(contours):
            # Contour come in units proportionnal to size of meshgrid
            # one want to scale to units of kx and ky
            if bandObject.a == bandObject.b:
                x = contour[:, 0] / (bandObject.res_xy_rough - 1) * pi
                y = contour[:, 1] / (bandObject.res_xy_rough - 1) * pi / (bandObject.b / bandObject.a)  # anisotropy
            else:
                x = (contour[:, 0] / (2*bandObject.res_xy_rough - 1) - 0.5) * 2*pi
                y = (contour[:, 1] / (2*bandObject.res_xy_rough - 1) - 0.5) * 2*pi / (bandObject.b / bandObject.a) # anisotropy
            # path
            ds = np.sqrt(np.diff(x)**2 + np.diff(y)**2)  # segment lengths
            s = np.zeros_like(x)  # arrays of zeros
            s[1:] = np.cumsum(ds)  # integrate path, s[0] = 0

            number_of_points_on_contour = int(max(np.ceil(np.max(s) / (pi/self.res_xy)), 4)) # choose at least a minimum of 4 points per contour
            number_of_points_per_kz += number_of_points_on_contour

            # interpolate and remove the last point (not to repeat)
            s_int = np.linspace(0, np.max(s), number_of_points_on_contour) # path
            dks = (s_int[1]- s_int[0]) / bandObject.a  # dk path
            x_int = np.interp(s_int, s, x)[:-1]
            y_int = np.interp(s_int, s, y)[:-1]
            if bandObject.a == bandObject.b:
                # For tetragonal symmetry, rotate the contour to get the entire Fermi surface
                x_dump = x_int
                y_dump = y_int
                for angle in [pi / 2, pi, 3 * pi / 2]:
                    x_int_p, y_int_p = bandObject.rotation(x_int, y_int, angle)
                    x_dump = np.append(x_dump, x_int_p)
                    y_dump = np.append(y_dump, y_int_p)
                x_int = x_dump
                y_int = y_dump
            # Put in an array /////////////////////////////////////////////////////#
            if i == 0 and j == 0:  # for first contour and first kz
                kxf = x_int / bandObject.a
                kyf = y_int / bandObject.b
                # bandObject.a (and not b) because anisotropy is taken into account earlier
                kzf = kz * np.ones_like(x_int)
                dkf = dks * dkz * np.ones_like(x_int)
                dks = dks * np.ones_like(x_int)
                dkz = dkz * np.ones_like(x_int)
            else:
                kxf = np.append(kxf, x_int / bandObject.a)
                kyf = np.append(kyf, y_int / bandObject.b)
                kzf = np.append(kzf, kz * np.ones_like(x_int))
                dkf = np.append(dkf, dks * dkz * np.ones_like(x_int))
                dks = np.append(dks, dks * np.ones_like(x_int))
                dkz = np.append(dkz, dkz * np.ones_like(x_int))
        if bandObject.a == bandObject.b:
            # discretize one fourth of FS, therefore need * 4
            bandObject.number_of_points_per_kz_list.append(4 * number_of_points_per_kz)
        else:
            bandObject.number_of_points_per_kz_list.append(number_of_points_per_kz)
    # dim -> (n, i0) = (xyz, position on FS)
    kf = np.vstack([kxf, kyf, kzf])

    return kf, dkf

# bandObject = BandStructure(**params)
# marching_cube(epsilon=params["band_params"]["mu"], VelocityVisualize=True)
# VisualizeBandDiagram(bandObject)
# ts = [-0.95,-0.7,-0.5,-0.3,0.3,0.5,0.7,0.95]
# ts = np.linspace(-0.2,0.2,10)
# cmap = mpl.cm.get_cmap("jet", len(ts))
# colors = cmap(np.arange(len(ts)))
# colors[-1] = (1, 0, 0, 1)

# for j,t in enumerate(ts):
#     params["band_params"]["tzp"] = t
#     print("ts : " , str(t))
#     bandObject = BandStructure(**params)
#     VisualizeBandDiagram(bandObject,"tzp",colors[j])

# plt.show()

# marching_cube(epsilon=params["band_params"]["mu"], FigVisualize=False, VelocityVisualize=False)
# bandObject.march_square = True
# bandObject.runBandStructure(printDoping=False)

# start_time = time.time()
# condObject = Conductivity(bandObject, **params)
# condObject.runTransport()
# admrObj = ADMR([condObject], **params) 
# admrObj.runADMR()
# print(f"Simulation done in {time.time() - start_time:.2f} seconds")
# admrObj.figADMR(fig_save=False)

# admrObj.fileADMR(filename = "ADMR_small_ScattRate")

# with open(file_name, 'wb') as file:
    # pickle.dump(array_to_save, file)

