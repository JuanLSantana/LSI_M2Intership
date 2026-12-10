import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay

# Parse the CIF file
cif_file = "models/isotropic/QOscillation_TB/brillouin_zone_volume_correction/CrPdO2.cif"
structure = Structure.from_file(cif_file)

sga = SpacegroupAnalyzer(structure)
conv = sga.get_conventional_standard_structure()
prim = sga.get_primitive_standard_structure()



convBZ = conv.lattice.get_brillouin_zone()
primBZ = prim.lattice.get_brillouin_zone()


RL_basis = prim.lattice.reciprocal_lattice.matrix
print(RL_basis)
second_bz_vertices = []
for vertex in primBZ:
    for basis_vector in RL_basis:
        second_bz_vertices.append(vertex + basis_vector)

third_bz_vertices = []
for vertex in primBZ:
    for basis_vector in RL_basis:
        third_bz_vertices.append(vertex - basis_vector)

fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

for face in primBZ:
    vertices = np.array(face)
    # print(face)
    poly3d = Poly3DCollection([vertices])
    poly3d.set_alpha(0.5)
    poly3d.set_edgecolor('k')
    poly3d.set_facecolor('k')
    # ax.scatter(face[0],face[1],face[2],c="r")
    ax.add_collection3d(poly3d)

for face in second_bz_vertices:
    vertices = np.array(face)
    # print(face)
    poly3d = Poly3DCollection([vertices])
    poly3d.set_alpha(0.3)
    poly3d.set_edgecolor('k')
    poly3d.set_facecolor("b")
    # ax.scatter(face[0],face[1],face[2],c="r")
    ax.add_collection3d(poly3d)

for face in third_bz_vertices:
    vertices = np.array(face)
    # print(face)
    poly3d = Poly3DCollection([vertices])
    poly3d.set_alpha(0.3)
    poly3d.set_edgecolor('k')
    poly3d.set_facecolor("g")
    # ax.scatter(face[0],face[1],face[2],c="r")
    ax.add_collection3d(poly3d)
# SecondndBZ = [primBZ + r for r in prim.lattice]
# ax.add_collection3d(Poly3DCollection([RL_basis],alpha=0.5, linewidths=1, edgecolors='r'))
for vector in RL_basis:
    ax.quiver(0, 0, 0, vector[0], vector[1], vector[2], color='r')



ax.set_xlim([-2, 2])
ax.set_ylim([-2, 2])
ax.set_zlim([-2, 2])


plt.show()