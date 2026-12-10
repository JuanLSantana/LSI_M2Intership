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

def generate_surface_point_cloud(BZ,n_points = 5):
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
    bz = generate_surface_point_cloud(BZ)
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
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)

sga = SpacegroupAnalyzer(structure)
prim = sga.get_primitive_standard_structure()

primBZ = prim.lattice.get_brillouin_zone()
RL_basis = prim.lattice.reciprocal_lattice.matrix
print("Reciprocal basis : ", RL_basis)


start = time.time()

cloud = generate_surface_point_cloud(primBZ)

BZ = Delaunay(cloud)


def generate_random_cloud():
    x = rd.uniform(-1.25,1.25)
    y = rd.uniform(-1.25,1.25)
    z = rd.uniform(-1.25,1.25)
    return np.array([x,y,z])

n_points = 5

k_points = np.array([generate_random_cloud() for p in range(n_points)])
print("Initial array : \n", k_points)
print("~~~~~~~~~~~~~~~~~~")


# # is_inside_1BZ=[]
# # for i,p in enumerate(cl):
# is_inside_1BZ = BZ.find_simplex(cl) >= 0
# # print("first mask : \n", is_inside_1BZ)
# # is_inside_1BZ = np.array(is_inside_1BZ)
# FS = cl[is_inside_1BZ]
# ##~~~~~~~~plotting points in 1st BZ
# for point in FS:
#     ax.scatter(point[0],point[0],point[0],c = "k")
# #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~44
# print("First FS : \n",FS)
# print("~~~~~~~~~~~~")
# not_inside = np.array([not(el) for el in is_inside_1BZ])
# check_again = cl[not_inside]

G_vectors = np.array([np.array([0,0,0]),np.array([0,0,1]),np.array([1,0,0]),np.array([0,1,0]),np.array([0,0,-1]),np.array([-1,0,0]),np.array([0,-1,0]),np.array([1,0,1]),np.array([1,1,0]),np.array([0,1,1]),np.array([1,1,1]),-np.array([1,0,1]),-np.array([1,1,0]),-np.array([0,1,1]),-np.array([1,1,1]),np.array([0,0,2]),np.array([2,0,0]),np.array([0,2,0]),np.array([0,0,-2]),np.array([-2,0,0]),np.array([0,-2,0]),np.array([2,0,2]),np.array([2,2,0]),np.array([0,2,2]),np.array([2,2,2]),-np.array([2,0,2]),-np.array([2,2,0]),-np.array([0,2,2]),-np.array([2,2,2])])

cmap = mpl.cm.get_cmap("magma", len(G_vectors))
colors = cmap(np.arange(len(G_vectors)))
np.random.shuffle(colors)
# colors[-1] = (1, 0, 0, 1)
FS = np.empty((0,3))

translated_cloud = []
for i, bz in enumerate(G_vectors):
    displaced_bz_vertices = []
    for vertex in primBZ:
        displaced_bz_vertices.append(vertex + np.dot(RL_basis.T,bz))
    # is_inside_newBZ = []
    if k_points.size == 0:
        break
    print("\n Current Bz under investigation :", bz,"\n")
    # for k in range(len(cloud)):
    #     translated_cloud += [cloud[k,:] + np.dot(RL_basis.T,bz)]
    translated_cloud = generate_surface_point_cloud(displaced_bz_vertices)
    print("cloud translated \n")
    new_bz = Delaunay(np.array(translated_cloud))
    n_points = len(k_points)
    for j in range(n_points):
        is_inside_newBZ = new_bz.find_simplex(k_points) >= 0
    print("New mask :  \n", is_inside_newBZ)
    new_FS = k_points[is_inside_newBZ]-np.dot(RL_basis.T,bz)
    if (new_FS.size !=0):
        print_BZ(ax,displaced_bz_vertices,color=colors[i],alpha=0.1)

    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ Plotting the second_BZ_loc ~~~~~~~~~~~~~~~4
    for p in k_points[is_inside_newBZ]:#new_FS:
        ax.scatter(*p,c=colors[i],alpha = 0.3)
        p_tr = p - np.dot(RL_basis.T,bz)
        dist = p_tr-p
        ax.scatter(*p_tr,c=colors[i])
        ax.quiver(*p,*dist,length = 1, color=colors[i], arrow_length_ratio=0.1)
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FS = np.concatenate((FS,new_FS))
    print("New FS : \n", FS)
    not_inside = np.array([not(el) for el in is_inside_newBZ])
    k_points = k_points[not_inside]
    print("Remaining points for investigation : \n", k_points)


    # displaced_bz_vertices = []
    # for vertex in primBZ:
    #     displaced_bz_vertices.append(vertex + np.dot(RL_basis.T,bz))

print_BZ(ax,primBZ,alpha = 0.2)
# print_Delaunay(ax,primBZ)

ax.view_init(elev=43, azim=30)
ax.set_xlim([-2,2])
ax.set_ylim([-2,2])
ax.set_zlim([-2,2])

fig.savefig("Figures/Succesful_translation_to_1stBZ_5pts.pdf")
plt.show()













































print("Time taken : ", time.time()-start)