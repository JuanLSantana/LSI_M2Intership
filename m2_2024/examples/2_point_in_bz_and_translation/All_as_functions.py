import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay
import time
import random as rd
import matplotlib as mpl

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
    vertices_BZ = np.concatenate(BZ)
    cloud = []
    for i, v_i in enumerate(vertices_BZ):
        for j , v_j in enumerate(vertices_BZ):
            if not(i == j):
                cloud += [generate_equidistant_points(v_i,v_j,n_points)]
    return np.concatenate(cloud)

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

def print_Delaunay(ax,BZ):
    bz = generate_point_cloud(BZ)
    delaunay = Delaunay(bz)
    tr = delaunay.simplices
    for simplex in tr:
        vertices = bz[simplex]
        # print(face)
        poly3d = Poly3DCollection([vertices])
        poly3d.set_alpha(0.3)
        poly3d.set_edgecolor('k')
        poly3d.set_facecolor('k')
        # ax.scatter(face[0],face[1],face[2],c="r")
        ax.add_collection3d(poly3d)

def get_Gvectors():

    # Define the ranges for n1, n2, and n3
    n1_range = [-4,-3,-2,-1,0,1,2,3,4]#np.concatenate((-np.arange(4),np.arange(4)))  # [0, 1, 2, 3]
    n2_range = [-4,-3,-2,-1,0,1,2,3,4]#np.concatenate((-np.arange(4),np.arange(4)))  # [0, 1, 2, 3]
    n3_range = [-4,-3,-2,-1,0,1,2,3,4]#np.concatenate((-np.arange(7),np.arange(7)))  # [0, 1, 2, 3, 4, 5, 6]

    # Create a meshgrid for the ranges
    n1, n2, n3 = np.meshgrid(n1_range, n2_range, n3_range, indexing='ij')

    # Stack the meshgrid arrays and reshape
    combined = np.stack((n1, n2, n3), axis=-1).reshape(-1, 3)

    modulus = np.linalg.norm(combined, axis=1)

    # Sort the array based on the modulus
    sorted_indices = np.argsort(modulus)
    sorted_combined = combined[sorted_indices]
    return sorted_combined



    # return np.array([np.array([0,0,0]),np.array([0,0,1]),np.array([1,0,0]),np.array([0,1,0]),np.array([0,0,-1]),np.array([-1,0,0]),np.array([0,-1,0]),np.array([1,0,1]),np.array([1,1,0]),np.array([0,1,1]),np.array([1,1,1]),-np.array([1,0,1]),-np.array([1,1,0]),-np.array([0,1,1]),-np.array([1,1,1]),np.array([0,0,2]),np.array([2,0,0]),np.array([0,2,0]),np.array([0,0,-2]),np.array([-2,0,0]),np.array([0,-2,0]),np.array([2,0,2]),np.array([2,2,0]),np.array([0,2,2]),np.array([2,2,2]),-np.array([2,0,2]),-np.array([2,2,0]),-np.array([0,2,2]),-np.array([2,2,2]),np.array])


fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)

sga = SpacegroupAnalyzer(structure)
prim = sga.get_primitive_standard_structure()
prim_BZ = prim.lattice.get_brillouin_zone()


def Fermi_Surface(prim,k_points,density_of_cloud = 5,Visualize_quiver = False,savefig =False):
    primBZ = prim.lattice.get_brillouin_zone()
    RL_basis = prim.lattice.reciprocal_lattice.matrix

    G_vectors = get_Gvectors()

    if Visualize_quiver:
        cmap = mpl.cm.get_cmap("magma", len(G_vectors))
        colors = cmap(np.arange(len(G_vectors)))
        np.random.shuffle(colors)

    FS = np.empty((0,3))

    cloud = []
    for i, bz in enumerate(G_vectors):
        bz_vertices = []
        for vertex in primBZ:
            bz_vertices.append(vertex + np.dot(RL_basis.T,bz))
    
        if k_points.size == 0:
            break
        print("\n Current Bz under investigation :", bz,"\n")
        
        cloud = generate_point_cloud(bz_vertices,n_points = density_of_cloud)
        print("cloud translated \n")

        new_bz = Delaunay(np.array(cloud))

        is_inside_newBZ = new_bz.find_simplex(k_points) >= 0
        print("New mask :  \n", is_inside_newBZ)

        new_FS = k_points[is_inside_newBZ]-np.dot(RL_basis.T,bz)

        if Visualize_quiver:
            if i == 0:
                color = "k"
            else:
                color = colors[i]
            if (new_FS.size !=0):
        
                print_BZ(ax,bz_vertices,color=color,alpha=0.1)

            for p in k_points[is_inside_newBZ]:#new_FS:
                ax.scatter(*p,c=color,alpha = 0.3)
                p_tr = p - np.dot(RL_basis.T,bz)
                dist = p_tr-p
                ax.scatter(*p_tr,c=color)
                ax.quiver(*p,*dist,length = 1, color=color, arrow_length_ratio=0.1)

        FS = np.concatenate((FS,new_FS))
        print("New FS : \n", FS)

        not_inside = np.array([not(el) for el in is_inside_newBZ])
        k_points = k_points[not_inside]

        print("Remaining points for investigation : \n", k_points)
    
    if Visualize_quiver:
        print_BZ(ax,primBZ,alpha = 0.2)
        # print_Delaunay(ax,primBZ)

        ax.view_init(elev=45, azim=45)
        ax.set_xlim([-2,2])
        ax.set_ylim([-2,2])
        ax.set_zlim([-2,2])
        if savefig:
            fig.savefig("Succesful_translation_to_1stBZ_5pts.pdf")
        plt.show()
    return FS

def generate_random_cloud():
    x = rd.uniform(-1.75,0)
    y = rd.uniform(-1.75,0)
    z = rd.uniform(-0.75,0.75)
    return np.array([x,y,z])

n_points = 15

# k_points = np.array([generate_random_cloud() for p in range(n_points)])

# Parse the CIF file
cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)
analyzer = SpacegroupAnalyzer(structure)
primitive_structure = analyzer.get_primitive_standard_structure()
lattice = primitive_structure.lattice
print(lattice)
reciprocal_lattice = primitive_structure.lattice.reciprocal_lattice
# Compute the Wigner-Seitz cell (First Brillouin Zone)
wigner_seitz_cell = reciprocal_lattice.get_wigner_seitz_cell()


# Generate a structured grid in the fractional coordinates
n = 20  # Number of divisions along each axis
frac_kx = np.linspace(-0.5, 0.5, n)
frac_ky = np.linspace(-0.5, 0.5, n)
frac_kz = np.linspace(-0.5, 0.5, n)
frac_kgrid = np.array(np.meshgrid(frac_kx, frac_ky, frac_kz)).T.reshape(-1, 3)

# Compute energies at each point in the grid
cart_kgrid = reciprocal_lattice.get_cartesian_coords(frac_kgrid)

FS = Fermi_Surface(prim,cart_kgrid,Visualize_quiver=False,savefig=False)

print_BZ(ax,prim_BZ)
ax.scatter(FS[:,0],FS[:,1],FS[:,2],c = "r",alpha = 0.5)
ax.view_init(elev=43, azim=30)
ax.set_xlim([-2,2])
ax.set_ylim([-2,2])
ax.set_zlim([-2,2])

plt.show()