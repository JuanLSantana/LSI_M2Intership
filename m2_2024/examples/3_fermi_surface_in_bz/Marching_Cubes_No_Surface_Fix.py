import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.core.operations import SymmOp
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay
import time
import random as rd
import matplotlib as mpl

def rotate_points(points, angle_degrees, axis='z'):
    angle_radians = np.radians(angle_degrees)
    if axis == 'z':
        rotation_matrix = [
            [np.cos(angle_radians), -np.sin(angle_radians), 0],
            [np.sin(angle_radians), np.cos(angle_radians), 0],
            [0, 0, 1]
        ]
    elif axis == 'x':
        rotation_matrix = [
            [1, 0, 0],
            [0, np.cos(angle_radians), -np.sin(angle_radians)],
            [0, np.sin(angle_radians), np.cos(angle_radians)]
        ]
    elif axis == 'y':
        rotation_matrix = [
            [np.cos(angle_radians), 0, np.sin(angle_radians)],
            [0, 1, 0],
            [-np.sin(angle_radians), 0, np.cos(angle_radians)]
        ]
    else:
        raise ValueError("Invalid axis, choose from 'x', 'y', or 'z'")
    
    rotation_op = SymmOp.from_rotation_and_translation(rotation_matrix, [0, 0, 0])
    
    rotated_points = [rotation_op.operate(point) for point in points]
    
    return np.array(rotated_points)

def plot_cube_faces(ax):

    # Define the vertices of the cube
    vertices = np.array([[-0.5, -0.5, -0.5],
                         [0.5, -0.5, -0.5],
                         [0.5, 0.5, -0.5],
                         [-0.5, 0.5, -0.5],
                         [-0.5, -0.5, 0.5],
                         [0.5, -0.5, 0.5],
                         [0.5, 0.5, 0.5],
                         [-0.5, 0.5, 0.5]])
    
    # Define the faces of the cube
    faces = [[vertices[j] for j in [0, 1, 2, 3]],
             [vertices[j] for j in [4, 5, 6, 7]],
             [vertices[j] for j in [0, 1, 5, 4]],
             [vertices[j] for j in [2, 3, 7, 6]],
             [vertices[j] for j in [1, 2, 6, 5]],
             [vertices[j] for j in [4, 7, 3, 0]]]
    
    # Plot the faces
    poly3d = Poly3DCollection(faces, facecolors='cyan', linewidths=1, edgecolors='r', alpha=.25)
    ax.add_collection3d(poly3d)
    
    ax.set_xlabel('kx')
    ax.set_ylabel('ky')
    ax.set_zlabel('kz')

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
        # face = rotate_points(face,90,axis ='z')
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
#||||||||||| Attention this was the old Fermi_surface function, the name was modified |||||||||||||||||1
def translatation_to_1stBZ(prim,k_points,ax,density_of_cloud = 5,Visualize_quiver = False,savefig =False):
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
            # vertex = rotate_points(vertex,90,axis ='z') ## ROTATION OF THE BZ BY 90º
            bz_vertices.append(vertex + np.dot(RL_basis.T,bz))
        #~~~~~~~~Trying to rotate the Brillouin Zone~~~~~~~~~~~~~~~~~~~~~
        # R = [[np.cos(90),-np.sin(90),0],[np.sin(90),np.cos(90),0],[0,0,1]]
        # bz_vertices = np.matmul(R,np.array(bz_vertices))
        #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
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
            if i==4:
                for p in k_points[is_inside_newBZ]:#new_FS:
                    print("point :", p)
                    ax.scatter(*p,c=color,alpha = 0.3)
                    p_tr = p - np.dot(RL_basis.T,bz)
                    dist = p_tr-p
                    ax.scatter(*p_tr,c=color)
                    ax.quiver(*p,*dist,length = 1, color=color, arrow_length_ratio=0.1)
            print("Fig printed")
        FS = np.concatenate((FS,new_FS))
        # print("New FS : \n", FS)

        not_inside = np.array([not(el) for el in is_inside_newBZ])
        k_points = k_points[not_inside]

        print("Remaining points for investigation : \n", len(k_points), "/",initial_n_points)
    
    # if Visualize_quiver:
    #     print_BZ(ax,primBZ,alpha = 0.2)
    #     # print_Delaunay(ax,primBZ)

    #     ax.view_init(elev=45, azim=45)
    #     ax.set_xlim([-2,2])
    #     ax.set_ylim([-2,2])
    #     ax.set_zlim([-2,2])
    #     if savefig:
    #         fig.savefig("Succesful_translation_to_1stBZ_5pts.pdf")
    #     plt.show()

    return FS
#||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||1
def BZ_mesh(cif_file,density_points = 30,Visualize = False,VisualizeTime = False):
    start = time.time()
    cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
    structure = Structure.from_file(cif_file)

    sga = SpacegroupAnalyzer(structure)
    prim = sga.get_primitive_standard_structure()
    
    reciprocal_lattice = prim.lattice.reciprocal_lattice


    n = density_points
    frac_kx = np.linspace(-0.5, 0.5, n)
    frac_ky = np.linspace(-0.5, 0.5, n)
    frac_kz = np.linspace(-0.5, 0.5, n)
    frac_kgrid = np.array(np.meshgrid(frac_kx, frac_ky, frac_kz)).T.reshape(-1, 3)

    cart_kgrid = reciprocal_lattice.get_cartesian_coords(frac_kgrid)

    BZ = translatation_to_1stBZ(prim,cart_kgrid,Visualize_quiver=False,savefig=False)
    print("Total time of mesh : ", time.time()-start)
    if Visualize:
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

        prim_BZ = prim.lattice.get_brillouin_zone()
        print_BZ(ax,prim_BZ)

        ax.scatter(BZ[:,0],BZ[:,1],BZ[:,2],c = "r",alpha = 0.2,s=0.5)
        ax.view_init(elev=43, azim=30)
        ax.set_xlim([-2,2])
        ax.set_ylim([-2,2])
        ax.set_zlim([-2,2])
        plt.show()
    
    return BZ.reshape(3,n,n,n)
#|||||||||||||||||||||||||| Attention this is NOT the old Fermi_surface fucntion which translate points to te 1st BZ, this one was renamed to translatation_to_1stBZ 1||||||||||||||||||||||||||||||||||||||||||||||||
def fermi_surface(cif_file,e,epsilon,density_points = 30,Visualize = False,Visualize_fracspace=False):

    cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
    structure = Structure.from_file(cif_file)

    sga = SpacegroupAnalyzer(structure)
    prim = sga.get_primitive_standard_structure()
    
    reciprocal_lattice = prim.lattice.reciprocal_lattice
    prim_basis = reciprocal_lattice.matrix

    n = density_points
    frac_kx = np.linspace(-0.5, 0.5, n)
    frac_ky = np.linspace(-0.5, 0.5, n)
    frac_kz = np.linspace(-0.5, 0.5, n)
    frac_kgrid = np.array(np.meshgrid(frac_kx, frac_ky, frac_kz))
    
    #~~~~~~~~~~~It seems to me that we are off only by a rotation~~~~~~~~~~~4
    def R(theta):
        theta = np.radians(theta)
        return [[np.cos(theta),-np.sin(theta),0],[np.sin(theta),np.cos(theta),0],[0,0,1]]
    
    cart_kgrid = np.matmul(np.matmul(prim_basis,R(90)).T,frac_kgrid.reshape(3,-1)).reshape(3,n,n,n)
    #~~~AND IT WAS TRUE ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~4

    # cart_kgrid = np.matmul(prim_basis.T,frac_kgrid.reshape(3,-1)).reshape(3,n,n,n)
    # cart_kgrid = reciprocal_lattice.get_cartesian_coords(frac_kgrid.reshape(3,-1).T).reshape(3,n,n,n)
    # print(cart_kgrid.shape)
    eps = e(*cart_kgrid)
    

    verts, faces, _, _ = marching_cubes(eps,
            level=epsilon, spacing=(frac_kx[1]-frac_kx[0],
                                    frac_ky[1]-frac_ky[0],
                                    frac_kz[1]-frac_kz[0]),
                                    method='lewiner')
    
    # Recenter the Fermi surface after Marching Cube in the center of the BZ
    verts[:,0] = verts[:,0] - frac_kx[-1]
    verts[:,1] = verts[:,1] - frac_ky[-1]
    verts[:,2] = verts[:,2] - frac_kz[-1]

    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')
    # verts = reciprocal_lattice.get_cartesian_coords(verts)
    verts = np.matmul(verts,prim_basis)
    verts = translatation_to_1stBZ(prim,verts,ax,Visualize_quiver=False)

    if Visualize:
        
        # fig = plt.figure()
        # ax = fig.add_subplot(111, projection='3d')
        
        prim_BZ = prim.lattice.get_brillouin_zone()
        
        print_BZ(ax,prim_BZ)
        # tri = Delaunay(fermi_surface)
        # simplices = tri.simplices

        # for simplex in simplices:
        #     tetra_points = fermi_surface[simplex]
        #     for i in range(4):
        #         for j in range(i + 1, 4):
        #             ax.plot([tetra_points[i, 0], tetra_points[j, 0]],
        #                     [tetra_points[i, 1], tetra_points[j, 1]],
        #                     [tetra_points[i, 2], tetra_points[j, 2]], color='r')

        
        ax.scatter(verts[:,0],verts[:,1],verts[:,2],c = "r",alpha = 0.2,s=0.5)
        ax.view_init(elev=40, azim=45)
        ax.set_xlim([-1.5,1.5])
        ax.set_ylim([-1.5,1.5])
        ax.set_zlim([-1.5,1.5])
        
        ax.set_xlabel(r"k$_x$")
        ax.set_ylabel(r"k$_y$")
        ax.set_zlabel(r"k$_z$")
        plt.show()
        # fig.savefig("Complicated_FS_demonstration.pdf")
    if Visualize_fracspace:
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

        prim_BZ = prim.lattice.get_brillouin_zone()
        # print_BZ(ax,prim_BZ)

        eps = e(*cart_kgrid)

        verts, faces, _, _ = marching_cubes(eps,
                level=epsilon, spacing=(frac_kx[1]-frac_kx[0],
                                        frac_ky[1]-frac_ky[0],
                                        frac_kz[1]-frac_kz[0]),
                                        method='lewiner')

        # Recenter the Fermi surface after Marching Cube in the center of the BZ
        verts[:,0] = verts[:,0] - frac_kx[-1]
        verts[:,1] = verts[:,1] - frac_ky[-1]
        verts[:,2] = verts[:,2] - frac_kz[-1]
        ax.scatter(verts[:,0],verts[:,1],verts[:,2],c = "b",alpha = 0.2,s=0.5)
        plot_cube_faces(ax)
        ax.view_init(elev=43, azim=30)
        ax.set_xlim([-0.7,0.7])
        ax.set_ylim([-0.7,0.7])
        ax.set_zlim([-0.7,0.7])

        plt.show()


    return fermi_surface


def trial_disp(x,y,z):
    return x**2+y**2+z**2
    # return x**3-y+4*z

def PdCoO2_dispersion(kx,ky,kz):
    energy_scale = -470#-789
    mu = -0.0#"mu":-0.35,
    t = energy_scale  #'t' : 1.0 ,
    tp = 0.192/(energy_scale*1e-3)*t   #'tp' : -0.044344122151911115 ,
    tpp = 0.4/(energy_scale*1e-3)*t  #'tpp' : -0.1325595408156171 ,
    tppp =  0#0.0020714352142975996 ,
    tz = 0.001*t
    a = 2.86
    b = 2.86
    c = 17.87
    return -mu + t*(2*np.cos(np.sqrt(3)/2*a*kx)*np.cos(1/2*b*ky) + np.cos(b*ky)) + tp*(2*np.cos(np.sqrt(3)/2*a*kx)*np.cos(3/2*b*ky) + np.cos(np.sqrt(3)*a*kx)) + tpp + tz

def e_close(kx,ky,kz):#,tz = 0,tzp = 0):
    energy_scale = -470#-789
    mu = -0.0#"mu":-0.35,
    t = energy_scale  #'t' : 1.0 ,
    tp = 0.3*t   #'tp' : -0.044344122151911115 ,
    tpp = 0.001*t  #'tpp' : -0.1325595408156171 ,
    tppp =  0.00*t#0.0020714352142975996 ,
    tz = 0.00*t
    tzp = 0

    a = 2.86
    b = 2.86
    c = 17.87

    return t*(np.cos(a*ky) + np.cos(np.sqrt(3)*a*kx/2 - a*ky/2) + np.cos(-np.sqrt(3)*a*kx/2 - a*ky/2)) + tp*(np.cos(np.sqrt(3)*a*kx) + np.cos(np.sqrt(3)*a*kx/2 - 3*a*ky/2) + np.cos(-np.sqrt(3)*a*kx/2 - 3*a*ky/2)) + tpp*(np.cos(2*a*ky) + np.cos(np.sqrt(3)*a*kx - a*ky) + np.cos(-np.sqrt(3)*a*kx - a*ky)) + tppp*(np.cos(np.sqrt(3)*a*kx/2 - 5*a*ky/2) + np.cos(np.sqrt(3)*a*kx/2 + 5*a*ky/2) + np.cos(np.sqrt(3)*a*kx - 2*a*ky) + np.cos(np.sqrt(3)*a*kx + 2*a*ky) + np.cos(3*np.sqrt(3)*a*kx/2 - a*ky/2) + np.cos(3*np.sqrt(3)*a*kx/2+a*ky/2)) + tz*(np.cos(np.sqrt(3)*a*kx/3+c*kz/3) + np.cos(-np.sqrt(3)*a*kx/6+a*ky/2+c*kz/3) + np.cos(-np.sqrt(3)*a*kx/6-a*ky/2+c*kz/3)) + tzp*(np.cos(-2*np.sqrt(3)*a*kx/3+c*kz/3) + np.cos(np.sqrt(3)*a*kx/3 - a*ky + c*kz/3) + np.cos(np.sqrt(3)*a*kx/3+a*ky + c*kz/3))


cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
fermi_surface(cif_file,e_close,0,density_points=45,Visualize=True,Visualize_fracspace=True)



#|||||||||||||||||||It seems to work but we see the expected mistake in the surfaces ||||||||||||||||||||||