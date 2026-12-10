import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay

# Parse the CIF file
cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)

sga = SpacegroupAnalyzer(structure)
conv = sga.get_conventional_standard_structure()
prim = sga.get_primitive_standard_structure()

primBZ = prim.lattice.get_brillouin_zone()
RL_basis = prim.lattice.reciprocal_lattice.matrix

def is_point_in_polyhedron(polyhedron, point):
    """
    Check if a point is inside a 3D polyhedron.

    Parameters:
    polyhedron (array-like): List of points (Nx3) defining the vertices of the polyhedron.
    point (array-like): The point (1x3) to check.

    Returns:
    bool: True if the point is inside the polyhedron, False otherwise.
    """
     # Ensure the polyhedron is a 2D array and point is a 1D array
    polyhedron = np.array(polyhedron)
    point = np.array(point)

    # Check if the shapes are correct
    if polyhedron.ndim != 2 or polyhedron.shape[1] != 3:
        raise ValueError("polyhedron must be a Nx3 array")
    if point.ndim != 1 or point.shape[0] != 3:
        raise ValueError("point must be a 1x3 array")

    # Create a Delaunay triangulation from the polyhedron vertices
    delaunay = Delaunay(polyhedron)
    
    # Check if the point is inside the convex hull of the triangulation
    return delaunay.find_simplex(point) >= 0


point = [0,0,0]

# print(primBZ[0])
# print("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~")
# print(primBZ[1])
# print("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~")
# print(primBZ[2])

# tr = Delaunay(pr)
all_vertices = np.concatenate(primBZ)
print(all_vertices)
print(is_point_in_polyhedron(all_vertices,point))

fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

BZ = Delaunay(all_vertices)
tr = BZ.simplices

for simplex in tr:
    vertices = all_vertices[simplex]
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