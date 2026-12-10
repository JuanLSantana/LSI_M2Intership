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
from scipy.interpolate import LinearNDInterpolator
from skimage import measure
from scipy.interpolate import griddata

def generate_grid_for_facet(facet, resolution=10, Visualize = False):
    """
    Generate a grid of points for a given facet.
    
    :param facet: List of 3D points defining the vertices of the facet.
    :param resolution: The resolution of the grid (number of points along each dimension).
    :return: List of 3D points describing the grid.
    """
    # Ensure facet is an array
    facet = np.array(facet)
    
    # Determine the bounding box of the facet
    min_corner = np.min(facet, axis=0)
    max_corner = np.max(facet, axis=0)
    
    # Create grid points within the bounding box
    grid_x, grid_y = np.mgrid[min_corner[0]:max_corner[0]:complex(resolution),
                              min_corner[1]:max_corner[1]:complex(resolution)]
    
    # Interpolate z values for the grid points using LinearNDInterpolator
    interpolator = LinearNDInterpolator(facet[:, :2], facet[:, 2])
    grid_z = interpolator(grid_x, grid_y)
    
    # Flatten the grid arrays and combine into a list of 3D points
    grid_points = np.vstack([grid_x.ravel(), grid_y.ravel(), grid_z.ravel()]).T
    
    # Remove points with NaN values
    grid_points = grid_points[~np.isnan(grid_points).any(axis=1)]

    if Visualize:
        ax.scatter(grid_points[:,0],grid_points[:,1],grid_points[:,2], c='r', marker='o', s = 1)
    
    return grid_points

def generate_grids_for_facets(facets, resolution=10):
    """
    Generate grids of points for a list of facets.
    
    :param facets: List of facets, each defined by a list of 3D points.
    :param resolution: The resolution of the grid for each facet.
    :return: List of lists of 3D points describing the grid of each facet.
    """
    grids = []
    for facet in facets:
        grid_points = generate_grid_for_facet(facet, resolution)
        grids.append(grid_points)

    return grids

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


def single_surface_grid(vertices,resolution,Visualize = False):
    vertex_grid = []
    n_vertices = len(vertices)
    print("Vertices to investigate : ", vertices, "\n Number of vetices : ",  n_vertices)
    if n_vertices % 2 != 0:
        print("Number of vertices is odd, vertex_grid not possible for now")
        return
    
    n_parallel_sides = n_vertices//2
    for i in range(n_vertices):
        print(i)
        # print("Points to interpolate : ",vertices[i]," and ",vertices[i+1])
        if not(i == n_vertices-1):
            vertex_grid += [generate_equidistant_points(vertices[i],vertices[i+1],density = resolution)]
        else: 
            vertex_grid += [generate_equidistant_points(vertices[i],vertices[-1],density = resolution)]

    surface_grid = []

    for k in range(n_parallel_sides):
        for _ in range(resolution):
            surface_grid += [generate_equidistant_points(vertex_grid[k][_],vertex_grid[k+n_parallel_sides][_],resolution)]
    

    vertex_grid = np.concatenate(np.array(vertex_grid))
    surface_grid = np.concatenate(np.array(surface_grid))
    total_grid = np.concatenate((vertex_grid,surface_grid),axis = 0)

    if Visualize:
        ax.scatter(total_grid[:,0],total_grid[:,1],total_grid[:,2], c='r', marker='o', s = 1)

    return total_grid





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

def Visualize_meshgrid(ax,e,cif_file,res_x,res_y,res_z):
    eps, kgrid = tight_dispersion_grid(e,cif_file,res_x,res_y,res_z)
    ax.scatter(kgrid[:,0],kgrid[:,1],kgrid[:,2], c='r', marker='o', s = 1)
    return eps
    
def e(x,y,z):
    return x**2+y**2+z**2

def cut_to_firstBZ(prim,k_points):
        
    cloud = generate_point_cloud(prim,n_points = 5)
    print("cloud translated \n")
    new_bz = Delaunay(np.array(cloud))
    is_inside_firstBZ = new_bz.find_simplex(k_points) >= 0
    # print("New mask :  \n", is_inside_firstBZ)
    k_BZ = k_points[is_inside_firstBZ]
    return k_BZ

# def generate_1st_BZ_grid(cif_file,)

def dispersion_grid(e,cif_file,res_x=500, res_y=500, res_z=11):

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

    k_inside1BZ = cut_to_firstBZ(primBZ,k_points)

    # e_3D = e(k_inside1BZ[:,0],k_inside1BZ[:,1],k_inside1BZ[:,2])
    e_3D = 1
    return e_3D, k_inside1BZ #kxx, kyy, kzz, kx_a, ky_a, kz_a
# bandObject = BandStructure(**params)

def tight_dispersion_grid(e,cif_file,res_x=500, res_y=500, res_z=11):

    ## Generation of the 1BZ
    structure = Structure.from_file(cif_file)#"\Usuario\Documents\M2_ICFP\Internship\LSI\GitHub_JuanL_Branch\cuprates_transport\cuprates_transport\Specific_for_PdCoO2_June_2024\cif_files\CoPdO2_Prim_Cell.cif")

    sga = SpacegroupAnalyzer(structure)
    prim = sga.get_primitive_standard_structure()
    conv = sga.get_conventional_standard_structure()
    primBZ = prim.lattice.get_brillouin_zone()
    print(primBZ)
    # primBZ = np.concatenate(primBZ)

    kgrid_surface = generate_grids_for_facets(primBZ,resolution=10)
    kgrid_surface = np.concatenate(kgrid_surface)
    print("Surface points : ", kgrid_surface )
    # kgrid = generate_point_cloud(kgrid,n_points=5)
    # k_inside1BZ = cut_to_firstBZ(primBZ,kgrid)
    _, kgrid_volume = dispersion_grid(e,cif_file,res_x,res_y,res_z)
    print("Volume points : " , kgrid_volume)

    print("Shapes, vol and surf : ", kgrid_volume.shape,kgrid_surface.shape)
    kgrid = np.concatenate((kgrid_surface,kgrid_volume),axis = 0)
    
    x = kgrid[:, 0]
    y = kgrid[:, 1]
    z = kgrid[:, 2]


    # e_3D = e(x,y,z)
    e_3D = 1
    return e_3D, kgrid


def trial_disp(x,y,z):
    return x**2/3 + y**2 + z**2*3

cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)

# Analyze the structure to find the space group
analyzer = SpacegroupAnalyzer(structure)
prim = analyzer.get_primitive_standard_structure()
BZ_vertices = prim.lattice.get_brillouin_zone()
RL_basis = prim.lattice.reciprocal_lattice.matrix

fig = plt.figure()
ax = fig.add_subplot(111,projection='3d')
# Visualize_High_Symm_points(ax,prim)
# Visualize_meshgrid(ax,trial_disp,cif_file,15,15,15)
# single_surface_grid(BZ_vertices[0],10,Visualize=True)
generate_grid_for_facet(BZ_vertices[1],resolution = 40,Visualize=True)
print_BZ(ax,prim.lattice.get_brillouin_zone())
ax.view_init(elev=43, azim=30)
ax.set_xlim([-2,2])
ax.set_ylim([-2,2])
ax.set_zlim([-2,2])
plt.show()