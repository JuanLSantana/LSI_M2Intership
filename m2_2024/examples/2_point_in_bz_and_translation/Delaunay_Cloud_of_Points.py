import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay
import time

def generate_equidistant_points(point1, point2, density):
    """
    Generate equidistant points between two points in 3D space.
    
    Parameters:
    - point1: A tuple or list of coordinates (x1, y1, z1)
    - point2: A tuple or list of coordinates (x2, y2, z2)
    - density: Number of points to generate between point1 and point2
    
    Returns:
    - points: A list of equidistant points in 3D space
    """
    # Convert points to numpy arrays for easier manipulation
    p1 = np.array(point1)
    p2 = np.array(point2)
    
    # Generate linearly spaced numbers between 0 and 1
    t_values = np.linspace(0, 1, density + 2)  # +2 to include the endpoints
    
    # Interpolate points
    points = [p1 + t * (p2 - p1) for t in t_values]
    
    return points

def generate_surface_point_cloud(BZ,n_points = 5):
    vertices_BZ = np.concatenate(BZ)
    n_pairs_of_vertices = len(vertices_BZ)*(len(vertices_BZ)-1)
    # cloud = np.ndarray((n_points,n_pairs_of_vertices))
    cloud = []
    for i, v_i in enumerate(vertices_BZ):
        for j , v_j in enumerate(vertices_BZ):
            if not(i == j):
                # cloud[:,i*len(vertices_BZ)+j] = generate_equidistant_points(v_i,v_j,n_points)
                cloud += [generate_equidistant_points(v_i,v_j,n_points)]
    return np.concatenate(cloud)

cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)

sga = SpacegroupAnalyzer(structure)
prim = sga.get_primitive_standard_structure()

primBZ = prim.lattice.get_brillouin_zone()

cloud = generate_surface_point_cloud(primBZ)

BZ = Delaunay(cloud)

tr = BZ.simplices

fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

for simplex in tr:
    vertices = cloud[simplex]
    # print(face)
    poly3d = Poly3DCollection([vertices])
    poly3d.set_alpha(0.3)
    poly3d.set_edgecolor('k')
    poly3d.set_facecolor('k')
    # ax.scatter(face[0],face[1],face[2],c="r")
    ax.add_collection3d(poly3d)

# for face in primBZ[0]:
#     ax.scatter(face[0],face[1],face[2],c="r")

# for face in primBZ[1]:
#     ax.scatter(face[0],face[1],face[2],c="green")

# for face in primBZ[2]:
#     ax.scatter(face[0],face[1],face[2],c="yellow")
ax.set_xlim([-2,2])
ax.set_ylim([-2,2])
ax.set_zlim([-2,2])
plt.show()

