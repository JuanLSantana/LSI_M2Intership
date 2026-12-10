import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.spatial import Delaunay
import matplotlib as mpl
from cuprates_transport.bandstructure_plotting import figDiscretizeFS3D, figDiscretizeFS2D, figMultipleFS2D
import math as mth
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.symmetry.kpath import KPathSeek
from cuprates_transport.admr import ADMR
import plotly.graph_objects as go
from skimage import measure

def plot_3d_mesh(verts, faces, alpha=0.7):
    """
    Plots a 3D mesh using Plotly.

    Parameters:
    verts (list of lists): List of vertices where each vertex is a list of [x, y, z] coordinates.
    faces (list of lists): List of faces where each face is a list of indices pointing to the vertices.
    alpha (float): Opacity of the mesh, default is 0.7.
    """

    # Create lists of x, y, z coordinates for each face
    x = []
    y = []
    z = []

    for face in faces:
        for vertex in face:
            x.append(verts[vertex][0])
            y.append(verts[vertex][1])
            z.append(verts[vertex][2])
        x.append(None)  # Adding None to create a break in the plotly graph
        y.append(None)
        z.append(None)

    # Create the plot
    fig = go.Figure(data=[go.Mesh3d(
        x=[v[0] for v in verts],
        y=[v[1] for v in verts],
        z=[v[2] for v in verts],
        i=[f[0] for f in faces],
        j=[f[1] for f in faces],
        k=[f[2] for f in faces],
        color = 'blue',
        opacity=alpha
    )])

    return fig
def plotBZ_plotly(BZ, color='black', alpha=0.3):
    """
    Plots a 3D Brillouin zone using Plotly.

    Parameters:
    BZ (list of lists): List of faces where each face is a list of vertices.
    color (str): Color of the edges and faces, default is 'k' (black).
    alpha (float): Opacity of the faces, default is 0.3.
    """
    fig = go.Figure()

    for face in BZ:
        vertices = np.array(face)
        x, y, z = vertices[:, 0], vertices[:, 1], vertices[:, 2]

        # Create a Mesh3d trace for the face
        fig.add_trace(go.Mesh3d(
            x=x,
            y=y,
            z=z,
            color=color,
            opacity=alpha,
            alphahull=0  # Ensures that faces are drawn exactly as defined
        ))

        # Add lines for the edges
        for i in range(len(vertices)):
            next_i = (i + 1) % len(vertices)
            fig.add_trace(go.Scatter3d(
                x=[vertices[i, 0], vertices[next_i, 0]],
                y=[vertices[i, 1], vertices[next_i, 1]],
                z=[vertices[i, 2], vertices[next_i, 2]],
                mode='lines',
                line=dict(color=color),
                showlegend=False
            ))

    return fig
def print_BZ(ax, BZ,color = "k", alpha = 0.3):
    for face in BZ:
        vertices = np.array(face)
        # print(face)
        poly3d = Poly3DCollection([vertices])
        poly3d.set_alpha(alpha)
        poly3d.set_edgecolor(color)
        poly3d.set_facecolor(color)
        # ax.scatter(face[0],face[1],face[2],c="r")
        ax.add_collection3d(poly3d)

def generate_equidistant_points(point1, point2, density):

    # Convert points to numpy arrays for easier manipulation
    p1 = np.array(point1)
    p2 = np.array(point2)
    
    # Generate linearly spaced numbers between 0 and 1
    t_values = np.linspace(0, 1, density + 2)  # +2 to include the endpoints
    
    # Interpolate points
    points = [p1 + t * (p2 - p1) for t in t_values]
    
    return points

def generate_point_cloud(BZ,n_points = 5):
    # vertices_BZ = np.concatenate(BZ)
    vertices_BZ = BZ
    cloud = []
    for i, v_i in enumerate(vertices_BZ):
        for j , v_j in enumerate(vertices_BZ):
            if not(i == j):
                cloud += [generate_equidistant_points(v_i,v_j,n_points)]
    return np.concatenate(cloud)

def cut_to_firstBZ(prim,k_points):
        
    cloud = generate_point_cloud(prim,n_points = 5)
    print("cloud translated \n")
    new_bz = Delaunay(np.array(cloud))
    is_inside_firstBZ = new_bz.find_simplex(k_points) >= 0
    # print("New mask :  \n", is_inside_firstBZ)
    k_BZ = k_points[is_inside_firstBZ]
    print("Shape in : ", k_points.shape, "Shape mask : ", is_inside_firstBZ.shape )
    return k_BZ, is_inside_firstBZ

def trial_disp(x,y,z):
    return x**2/3 + y**2 + z**2*3

def dispersion_grid(cif_file,res_x=500, res_y=500, res_z=11):

    ## Generation of the 1BZ
    structure = Structure.from_file(cif_file)#"\Usuario\Documents\M2_ICFP\Internship\LSI\GitHub_JuanL_Branch\cuprates_transport\cuprates_transport\Specific_for_PdCoO2_June_2024\cif_files\CoPdO2_Prim_Cell.cif")

    sga = SpacegroupAnalyzer(structure)
    prim = sga.get_primitive_standard_structure()
    conv = sga.get_conventional_standard_structure()
    primBZ = prim.lattice.get_brillouin_zone()
    primBZ = np.concatenate(primBZ)
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    
    kx_a = np.linspace(-np.max(primBZ[:,0]),np.max(primBZ[:,0]),res_x)
    ky_a = np.linspace(-np.max(primBZ[:,1]),np.max(primBZ[:,1]),res_y)
    kz_a = np.linspace(-np.max(primBZ[:,2]),np.max(primBZ[:,2]),res_z)

    kxx, kyy, kzz = np.meshgrid(kx_a, ky_a, kz_a, indexing='ij')
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ Cutting to 1st BZ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~4
    k_matrix_of_points = np.empty((res_x, res_y, res_z, 3))

    k_matrix_of_points[..., 0] = kxx
    k_matrix_of_points[..., 1] = kyy
    k_matrix_of_points[..., 2] = kzz

    k_points = k_matrix_of_points.reshape(-1,3)

    k_inside1BZ, mask = cut_to_firstBZ(primBZ,k_points)
    print(mask)
    mask = mask.reshape((res_x, res_y, res_z))
    # e_3D = e(k_inside1BZ[:,0],k_inside1BZ[:,1],k_inside1BZ[:,2])
    
    return kxx,kyy,kzz, kx_a,ky_a,kz_a, k_inside1BZ,mask #kxx, kyy, kzz, kx_a, ky_a, kz_a
# bandObject = BandStructure(**params)


def march_cubes_1BZ(cif_file,e,epsilon,res_x,res_y,res_z,Visualize_matplot = False,Visualize_plotly = False):

    kxx,kyy,kzz, kx_a,ky_a,kz_a, _,mask = dispersion_grid(cif_file,res_x, res_y,res_z)
    eps = e(kxx,kyy,kzz)
    print(eps.shape)
    verts, faces, _, _ = measure.marching_cubes(eps,
            level=epsilon, spacing=(kx_a[1]-kx_a[0],
                                    ky_a[1]-ky_a[0],
                                    kz_a[1]-kz_a[0]),
                                    method='lewiner',
                                    mask = mask)
    
    # Recenter the Fermi surface after Marching Cube in the center of the BZ
    verts[:,0] = verts[:,0] - kx_a[-1]
    verts[:,1] = verts[:,1] - ky_a[-1]
    verts[:,2] = verts[:,2] - kz_a[-1]

    if Visualize_matplot:


        ## Generation of the 1BZ
        structure = Structure.from_file(cif_file)#"\Usuario\Documents\M2_ICFP\Internship\LSI\GitHub_JuanL_Branch\cuprates_transport\cuprates_transport\Specific_for_PdCoO2_June_2024\cif_files\CoPdO2_Prim_Cell.cif")

        sga = SpacegroupAnalyzer(structure)
        prim = sga.get_primitive_standard_structure()
        primBZ = prim.lattice.get_brillouin_zone()




        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

        # Create a Poly3DCollection for the vertices and faces
        mesh = Poly3DCollection(verts[faces], alpha=0.7)
        mesh.set_edgecolor('k')

        # Add the collection to the plot
        ax.add_collection3d(mesh)
        ax.view_init(elev=45, azim=30)

        # Set plot limits
        ax.set_xlim(verts[:, 0].min()-0.5, verts[:, 0].max()+0.5)
        ax.set_ylim(verts[:, 1].min()-0.5, verts[:, 1].max()+0.5)
        ax.set_zlim(verts[:, 2].min()-0.5, verts[:, 2].max()+0.5)

        # Labels
        ax.set_xlabel(r'$k_x$')
        ax.set_ylabel(r'$k_y$')
        ax.set_zlabel(r'$k_z$')
        print_BZ(ax,primBZ,color = "b",alpha = 0.1)
        plt.show()

    if Visualize_plotly:
                ## Generation of the 1BZ
        structure = Structure.from_file(cif_file)#"\Usuario\Documents\M2_ICFP\Internship\LSI\GitHub_JuanL_Branch\cuprates_transport\cuprates_transport\Specific_for_PdCoO2_June_2024\cif_files\CoPdO2_Prim_Cell.cif")

        sga = SpacegroupAnalyzer(structure)
        prim = sga.get_primitive_standard_structure()
        primBZ = prim.lattice.get_brillouin_zone()

        fig_FS = plot_3d_mesh(verts,faces,alpha = 0.3)
        fig_BZ = plotBZ_plotly(primBZ,alpha = 0.1)
        for trace in fig_FS.data:
            fig_BZ.add_trace(trace)

        fig_BZ.update_layout(
            scene=dict(
            xaxis_title='kx',
            yaxis_title='ky',
            zaxis_title='kz'
        ))
        print("Saving ...")
        fig_BZ.write_image("BZ_plus_FS_plotly", format='pdf')
        print("Saved!")
# Show the combined figure
        fig_BZ.show()



cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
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
                    # "mu" : -0.0, #"mu":-0.35,
                    "t" : 1 ,   #'t' : 1.0 ,
                    "tp" : 0.192/0.789,
                    "mu" : 0.4/0.789, 
                    "tz" : 1e-12
                    },
    "res_xy": 50,
    "res_z": 30,
    "N_time": 1000,
    "Bamp": 0,
    "gamma_0": 2,
    "gamma_k": 0.,
    "power": 0,
    "T" : 15,
    "tight_binding" : "mu + " + e,
    "cif_file" : "Code\CoPdO2_Prim_Cell.cif",
    "dfdE_cut_percent" : 0.01,
    "N_epsilon" : 20,
}


def disp(x,y,z):
    global params
    bandObject = BandStructure(**params)
    return bandObject.e_3D_func(x,y,z)

march_cubes_1BZ(cif_file,disp,1,30,30,30,Visualize_plotly=True)