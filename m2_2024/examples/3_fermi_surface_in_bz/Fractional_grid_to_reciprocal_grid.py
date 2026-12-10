import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay


fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

def quiver_plot_from_matrix(matrix):
    # Number of vectors
    num_vectors = matrix.shape[1]
    
    # Origin points (all vectors start from origin)
    origin = np.zeros((3, num_vectors))
    
    # Extract x, y, and z components of the vectors
    X, Y, Z = origin
    U, V, W = matrix
    # Create a quiver plot
    ax.quiver(X, Y, Z, U, V, W, length=1.0, normalize=True)
    ax.set_xlim([-1.5, 1.5])
    ax.set_ylim([-1.5, 1.5])
    ax.set_zlim([-1.5, 1.5])
    # Add grid, labels, and title
    plt.grid()



def plot_meshgrids(meshgrid1, meshgrid2, color1='b', color2='r', alpha1=0.3, alpha2=0.):

    
    # Unpack the first meshgrid
    A1, B1, C1 = meshgrid1
    ax.scatter(A1, B1, C1, color=color1, alpha=alpha1, label='Meshgrid 1')
    
    # Unpack the second meshgrid
    A2, B2, C2 = meshgrid2
    ax.scatter(A2, B2, C2, color=color2, alpha=alpha2, label='Meshgrid 2')
    
    ax.set_xlabel('X Label')
    ax.set_ylabel('Y Label')
    ax.set_zlabel('Z Label')
    ax.legend()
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

def print_BZ(ax, prim,color = "k", alpha = 0.3):
    BZ = prim.lattice.get_brillouin_zone()
    for face in BZ:
        vertices = np.array(face)
        # print(face)
        poly3d = Poly3DCollection([vertices])
        poly3d.set_alpha(alpha)
        poly3d.set_edgecolor(color)
        poly3d.set_facecolor(color)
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

def Fermi_Surface(prim,k_points,density_of_cloud = 5,Visualize_quiver = False,savefig =False):
    primBZ = prim.lattice.get_brillouin_zone()
    RL_basis = prim.lattice.reciprocal_lattice.matrix

    G_vectors = get_Gvectors()
    initial_n_points = len(k_points)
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
        # print("New mask :  \n", is_inside_newBZ)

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
        # print("New FS : \n", FS)

        not_inside = np.array([not(el) for el in is_inside_newBZ])
        k_points = k_points[not_inside]

        print("Remaining points for investigation : \n", len(k_points), "/",initial_n_points)
    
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


cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)

sga = SpacegroupAnalyzer(structure)
prim = sga.get_primitive_standard_structure()

prim_lattice = prim.lattice


#~~~~~~~~~Grid in fractional coordinates~~~~~~~~~~~~~~~~~~~~~~~
n =  10# Number of divisions along each axis
frac_kx = np.linspace(-0.5, 0.5, n)
frac_ky = np.linspace(-0.5, 0.5, n)
frac_kz = np.linspace(-0.5, 0.5, n)
# frac_kgrid_trial = np.array(np.meshgrid(frac_kx, frac_ky, frac_kz)).T.reshape(-1, 3)
frac_kgrid_X, frac_kgrid_Y, frac_kgrid_Z = np.array(np.meshgrid(frac_kx,frac_ky,frac_kz))
# print("Fractional coordinates : shape -> ", frac_kgrid_X.shape, "; \n Array X : \n", frac_kgrid_X, "; \n Array Y : \n", frac_kgrid_Y,"; \n Array Z : \n", frac_kgrid_Z,)

frac_kgrid = np.array([frac_kgrid_X,frac_kgrid_Y,frac_kgrid_Z])

print("\n Fractional coordinates : shape -> ", frac_kgrid.reshape(3,-1).shape, "; \n Array X : \n", frac_kgrid.reshape(3,-1), "; \n")

prim_basis =  prim_lattice.reciprocal_lattice.matrix
b1 = prim_basis.T[:,0]
b2 = prim_basis.T[:,1]
b3 = prim_basis.T[:,2]

print("Reciprocal basis : {", b1,b2,b3," }")

print(prim_basis.T)
frac_kgrid = np.matmul(prim_basis.T,frac_kgrid.reshape(3,-1))
# print(" Reshaped array : shape -> ", frac_kgrid.shape, "; \n Array reshaped : \n", frac_kgrid, "; \n")
# frac_kgrid = frac_kgrid.reshape(3,n,n,n)
# print(" Returning to initial array : shape -> ", frac_kgrid.reshape(-1,3).reshape(3,n,n,n).shape, "; \n Array reshaped : \n", frac_kgrid.reshape(-1,3).reshape(3,n,n,n), "; \n  Is it equal? : ", frac_kgrid==frac_kgrid.reshape(-1,3).reshape(3,n,n,n))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#~~~~~~~~~~~~~~~~~Grid in reciprocal coordinates#~~~~~~~~~~~~~~~~

cart_kgrid = prim_lattice.get_cartesian_coords(np.array(frac_kgrid).reshape(3,-1).T).reshape(3,n,n,n)
# print("Cartesian coordinates : shape -> ", np.array(cart_kgrid).shape, "; \n Array : \n", cart_kgrid,  "\n")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~Plot the meshgrids~~~~~~~~~~~~~~~~~~~~~~~~~~~4

# plot_meshgrids(frac_kgrid,cart_kgrid)
quiver_plot_from_matrix(prim_basis.T)
print_BZ(ax,prim)

#~~~~~~~~~~~~~~~~~~~~~~ Trial to understand how the change of basis is done #~~~~~~~~~~~~~~
# print(np.max(frac_kgrid))
# for i in range(n):
#     for j in range(n):
#         for k in range(n):
#             print("Grid location : {", i,j,k,"}")
#             print("\n Fractional coordinates : ", frac_kgrid[:,i,j,k])
#             frac_kgrid[:,i,j,k] = frac_kgrid[:,i,j,k][0]*b1+frac_kgrid[:,i,j,k][1]*b2+frac_kgrid[:,i,j,k][2]*b3
#             print("\n Reciprocal lattice coordinates : ", frac_kgrid[:,i,j,k])
# print(np.max(frac_kgrid))
##|||||||||||||||||||||||| I understood, if one folds the points outside the 1BZ back to it, you have the BZ complete. This is the most straightforward way to do the basis. One ends up with the same problem in the surfaces however, and the traingulation will be completely fucked ||||||||||||||||||||||||||||||||||||||
# tk_1 = np.array([frac_kx[i]*b1 for i in range(n)] + np.array([frac_ky[i]*b2 for i in range(n)])+np.array([frac_kz[i]*b3 for i in range(n)]))
# tk_1 = -0.5*b1 -0.5*b2 + 0.5*b3
# # print(tk_1.shape, tk_1)
# # tk_2 = np.array([frac_ky[i]*b2 for i in range(n)])
# # tk_3 = np.array([frac_kz[i]*b3 for i in range(n)])

# ax.scatter(tk_1[0],tk_1[1],tk_1[2])
# # ax.scatter(tk_2[:,0],tk_2[:,1],tk_2[:,2])
# # ax.scatter(tk_3[:,0],tk_3[:,1],tk_3[:,2])

# X,Y,Z = frac_kgrid
# print(np.max(X))
# print(np.max(Y))
# print(np.max(Z))
# ax.scatter(X, Y, Z, color="r", alpha=0.3, label='kgrid')
#|||||||||||||||||||||||||||||||||||||||||||!!!Checking If I understood!!!|||||||||||||||||||||||||||||||||1


BZ = Fermi_Surface(prim,frac_kgrid.reshape(3,-1).T) 

ax.scatter(BZ[:,0],BZ[:,1],BZ[:,2],c="r",alpha =.3)

plt.show()


