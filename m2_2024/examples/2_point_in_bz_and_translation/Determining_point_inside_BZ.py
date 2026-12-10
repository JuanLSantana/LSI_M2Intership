import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay
import time
import random as rd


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

def generate_surface_point_cloud(BZ,n_points = 5):
    vertices_BZ = np.concatenate(BZ)
    cloud = []
    for i, v_i in enumerate(vertices_BZ):
        for j , v_j in enumerate(vertices_BZ):
            if not(i == j):
                cloud += [generate_equidistant_points(v_i,v_j,n_points)]
    return np.concatenate(cloud)

cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)

sga = SpacegroupAnalyzer(structure)
prim = sga.get_primitive_standard_structure()

primBZ = prim.lattice.get_brillouin_zone()
RL_basis = prim.lattice.reciprocal_lattice.matrix
start = time.time()

cloud = generate_surface_point_cloud(primBZ)
disp_bz_vertices = []
for vertex in primBZ:
    disp_bz_vertices.append(vertex + np.dot(RL_basis.T,[1,1,1]))
disp_cloud = generate_surface_point_cloud(disp_bz_vertices)
BZ = Delaunay(cloud)
disp_BZ = Delaunay(disp_cloud)

def generate_random_cloud():
    x = rd.uniform(-1.5,1.5)
    y = rd.uniform(-1.5,1.5)
    z = rd.uniform(-1.5,1.5)
    return np.array([x,y,z])

n_points = 20000

fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

for i in range(n_points):
    p = generate_random_cloud()
    is_inside = BZ.find_simplex(p) >= 0
    is_disp = disp_BZ.find_simplex(p) >= 0
    if is_inside:
        ax.scatter(p[0],p[1],p[2],c="r",s = 1,alpha = .7)
    elif is_disp:
        ax.scatter(p[0],p[1],p[2],c="b",s = 1,alpha = 0.7)
    else:
        ax.scatter(p[0],p[1],p[2],c="k",s = 1,alpha = 0.3)
print_BZ(ax,primBZ,alpha=0.2)
print_BZ(ax,disp_bz_vertices,color="b",alpha=0.2)

ax.view_init(elev=40, azim=30)
ax.set_xlabel(r"k$_x$")
ax.set_ylabel(r"k$_y$")
ax.set_zlabel(r"k$_z$")

print("Time taken : ", time.time()-start)

fig.savefig("Figures/Checking_if_point_is_in_which_BZ.pdf")
# plt.show()

