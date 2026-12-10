import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay, KDTree
import time
import random as rd
import matplotlib as mpl
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
from cuprates_transport.bandstructure_plotting import figDiscretizeFS3D, figDiscretizeFS2D, figMultipleFS2D
from skimage import measure
import plotly.graph_objects as go
import plotly.io as pio
pio.renderers.default = 'browser'

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ Dispersion ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
e_xy_nn = "t*(cos(a*ky) + cos(sqrt(3)*a*kx/2 - a*ky/2) + cos(-sqrt(3)*a*kx/2 - a*ky/2))"
e_xy_2nn = "tp*(cos(sqrt(3)*a*kx) + cos(sqrt(3)*a*kx/2 - 3*a*ky/2) + cos(-sqrt(3)*a*kx/2 - 3*a*ky/2))"
e_xy_3nn = "tpp*(cos(2*a*ky) + cos(sqrt(3)*a*kx - a*ky) + cos(-sqrt(3)*a*kx - a*ky))"
e_xy_4nn = "tppp*(cos(sqrt(3)*a*kx/2 - 5*a*ky/2) + cos(sqrt(3)*a*kx/2 + 5*a*ky/2) + cos(sqrt(3)*a*kx - 2*a*ky) + cos(sqrt(3)*a*kx + 2*a*ky) + cos(3*sqrt(3)*a*kx/2 - a*ky/2) + cos(3*sqrt(3)*a*kx/2+a*ky/2))"

e_z_nn = "tz*(cos(sqrt(3)*a*kx/3+c*kz/3) + cos(-sqrt(3)*a*kx/6+a*ky/2+c*kz/3) + cos(-sqrt(3)*a*kx/6-a*ky/2+c*kz/3))"
e_z_2nn = "tzp*(cos(-2*sqrt(3)*a*kx/3+c*kz/3) + cos(sqrt(3)*a*kx/3 - a*ky + c*kz/3) + cos(sqrt(3)*a*kx/3+a*ky + c*kz/3))"
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)

sga = SpacegroupAnalyzer(structure)
prim = sga.get_primitive_standard_structure()
conv_lattice = sga.get_conventional_standard_structure().lattice

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~4
params = {
    "band_name": "Try_out",
    "a": conv_lattice.a,#2.86,
    "b": conv_lattice.b,#2.86,
    "c": conv_lattice.c,#17.87,
    "energy_scale":-476.83964665736966,
    "band_params":{
                    "mu":-0.35,
                    't' : 1.0 ,
                    'tp' : -0.044344122151911115 ,
                    'tpp' : -0.1325595408156171 ,
                    'tppp' : 0.0020714352142975996 ,
                    'tz' : -0.,
                    'tzp' : -0. ,
                    't_f' : -0.0 ,
                    't_fp' : -0.0 ,
                    'tzpp' : -0.0 ,
                    'tz_f' : -0.0 ,
                    'tz_fp' : -0.0 ,
                    'tz_fpp' : -0.0 , 
                    },
    "res_xy": 30,
    "res_z": 10,
    "N_time": 1000,
    "e_xy" :  e_xy_nn + " + " + e_xy_2nn + " + " + e_xy_3nn + " + " + e_xy_4nn,
    "e_z" :   e_z_nn + " + " + e_z_2nn,
}
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~4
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

def Fermi_Surface(prim,k_points,density_of_cloud = 5,Visualize_quiver = False,savefig =False):
    primBZ = prim.lattice.get_brillouin_zone()
    RL_basis = prim.lattice.reciprocal_lattice.matrix

    G_vectors = get_Gvectors()

    if Visualize_quiver:
        fig = plt.figure()
        ax = fig.add_subplot(111,projection='3d')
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
            if (new_FS.size !=0):
                print_BZ(ax,bz_vertices,color=colors[i],alpha=0.1)

            for p in k_points[is_inside_newBZ]:#new_FS:
                ax.scatter(*p,c=colors[i],alpha = 0.3)
                p_tr = p - np.dot(RL_basis.T,bz)
                dist = p_tr-p
                ax.scatter(*p_tr,c=colors[i])
                ax.quiver(*p,*dist,length = 1, color=colors[i], arrow_length_ratio=0.1)

        FS = np.concatenate((FS,new_FS))
        print("New FS : \n", FS)

        not_inside = np.array([not(el) for el in is_inside_newBZ])
        k_points = k_points[not_inside]

        print("Remaining points for investigation : \n", k_points)
    
    if Visualize_quiver:
        print_BZ(ax,primBZ,alpha = 0.2)
        # print_Delaunay(ax,primBZ)

        ax.view_init(elev=45, azim=30)
        ax.set_xlim([-2,2])
        ax.set_ylim([-2,2])
        ax.set_zlim([-2,2])
        if savefig:
            fig.savefig("Succesful_translation_to_1stBZ_5pts.pdf")
        plt.show()
    return FS

def cut_to_firstBZ(prim,k_points):
        
    cloud = generate_point_cloud(prim,n_points = 5)
    print("cloud translated \n")
    new_bz = Delaunay(np.array(cloud))
    is_inside_firstBZ = new_bz.find_simplex(k_points) >= 0
    # print("New mask :  \n", is_inside_firstBZ)
    k_BZ = k_points[is_inside_firstBZ]
    return k_BZ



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

    k_inside1BZ = cut_to_firstBZ(prim,k_points)

    e_3D = e(k_inside1BZ[:,0],k_inside1BZ[:,1],k_inside1BZ[:,2])
    return e_3D, k_inside1BZ #kxx, kyy, kzz, kx_a, ky_a, kz_a
# bandObject = BandStructure(**params)

def get_kpoint(kx,ky,kz,i,j,k):
    return np.array([kx[i],ky[j],kz[k]])

def dispersion(x,y,z):
    return x**2+y**2+z**2

def marching_cube(prim, e, epsilon = 0, density_of_cloud = 5, FigVisualize = False,savefig =False):
    ## Structure
    primBZ = prim.lattice.get_brillouin_zone()
    RL_basis = prim.lattice.reciprocal_lattice.matrix
    ## Dispersion
    global bandObject
#     # Generate a uniform meshgrid
    e_3D, kxx, kyy, kzz, kx_a, ky_a, kz_a = dispersion_grid(e,params["res_xy"],
        params["res_xy"], params["res_z"])
    ## This matrix is s.t. K[i,j,k] gives the point that generated e_3D(kx[i],ky[j],kz[k])
    k_matrix_of_points = np.empty((e_3D.shape[0], e_3D.shape[1], e_3D.shape[2], 3))

    k_matrix_of_points[..., 0] = kxx
    k_matrix_of_points[..., 1] = kyy
    k_matrix_of_points[..., 2] = kzz

    k_points = k_matrix_of_points.reshape(-1,3)
    print(k_points.shape, "~~~~~~~~~~~k-points : ", k_points)
    e_3D_flattened = e_3D.reshape(-1,3)
    print(e_3D_flattened.shape, "~~~~~~~~~~~dispersion : ", e_3D_flattened)
    #RL lattice vectors
    G_vectors = get_Gvectors()

    # if Visualize_quiver:
    #     fig = plt.figure()
    #     ax = fig.add_subplot(111,projection='3d')
    #     cmap = mpl.cm.get_cmap("magma", len(G_vectors))
    #     colors = cmap(np.arange(len(G_vectors)))
    #     np.random.shuffle(colors)


    kf_per_surface = []
    dkf_per_surface = []
    # FS = np.empty((0,3))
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

        k_points_inside = k_points[is_inside_newBZ]
        # new_FS = k_points_inside-np.dot(RL_basis.T,bz)
        dispersion_inside = e_3D_flattened[is_inside_newBZ]
        ##~~~~~~~~~~~~~~~~~~~Carrying out the marching cubes~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        # max_kx = np.max(k_points_inside[:, 0])
        # max_ky = np.max(k_points_inside[:, 1])
        # max_kz = np.max(k_points_inside[:, 2])
        verts, faces, _, _ = measure.marching_cubes(dispersion_inside,
            level=epsilon, spacing=(kx_a[1]-kx_a[0],
                                    ky_a[1]-ky_a[0],
                                    kz_a[1]-kz_a[0]),
                                    method='lewiner')
        
        FS = verts - np.dot(RL_basis.T,bz)
        #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        # if Visualize_quiver:
        #     if (new_FS.size !=0):
        #         print_BZ(ax,bz_vertices,color=colors[i],alpha=0.1)

        #     for p in k_points[is_inside_newBZ]:#new_FS:
        #         ax.scatter(*p,c=colors[i],alpha = 0.3)
        #         p_tr = p - np.dot(RL_basis.T,bz)
        #         dist = p_tr-p
        #         ax.scatter(*p_tr,c=colors[i])
        #         ax.quiver(*p,*dist,length = 1, color=colors[i], arrow_length_ratio=0.1)

        kf_per_surface += [FS]
        dkf_per_surface += [faces] 
        print("New FS : \n", FS)

        not_inside = np.array([not(el) for el in is_inside_newBZ])
        k_points = k_points[not_inside]

        print("Remaining points for investigation : \n", k_points)

        surface = go.Mesh3d(
        x=FS[:, 0],
        y=FS[:, 1],
        z=FS[:, 2],
        i=faces[:, 0],
        j=faces[:, 1],
        k=faces[:, 2],
        # intensity=vz,
        # colorscale='Plasma',  # You can choose other colormaps here
        # colorbar=dict()
        )
# 
        if FigVisualize == True:
            fig = go.Figure(data=[surface])
            fig.update_layout(
                scene=dict(
                    xaxis=dict(showgrid=False, showticklabels=False, zeroline=False),
                    yaxis=dict(showgrid=False, showticklabels=False, zeroline=False),
                    zaxis=dict(showgrid=False, showticklabels=False, zeroline=False)
                ),
                margin=dict(l=0, r=0, b=0, t=0)
            )

        

    
    # if Visualize_quiver:
    #     print_BZ(ax,primBZ,alpha = 0.2)
    #     # print_Delaunay(ax,primBZ)

    #     ax.view_init(elev=45, azim=30)
    #     ax.set_xlim([-2,2])
    #     ax.set_ylim([-2,2])
    #     ax.set_zlim([-2,2])
    #     if savefig:
    #         fig.savefig("Succesful_translation_to_1stBZ_5pts.pdf")
    #     plt.show()
    if FigVisualize:
        fig.show()
    set_of_kf_points = np.empty([0,3])
    set_of_dkf = []
    # for s, vertex in enumerate(kf_per_surface):
    #     faces = dkf_per_surface[s]
    #     triangles = vertex[faces]
    #     # Calculate areas
    #     sides = np.diff(triangles, axis=-2)
    #     # vectors that represent the sides of the triangles
    #     normal_vecs = np.cross(sides[...,0,:], sides[...,1,:])
    #     # cross product of two vectors
    #     # of the faces to calculate the areas of the triangles
    #     areas = np.linalg.norm(normal_vecs, axis=-1)/2
    #     # calculate the area of the triangles
    #     # by taking the norm of the cross product vector and divide by 2

    #     # Compute weight of each kf in surface integral
    #     dkf = np.zeros(len(vertex))
    #     verts_repeated = faces.flatten() # shape is (3*N_faces)
    #     weights = np.repeat(areas/3, 3)  #1/3 for the volume of an irregular triangular prism
    #     dkf += np.bincount(verts_repeated, weights)
    #     kf = verts.transpose()

    #     set_of_kf_points = np.concatenate(set_of_kf_points,kf) 
    #     set_of_dkf = np.concatenate(set_of_dkf,dkf)


    return set_of_kf_points, set_of_dkf

marching_cube(prim,dispersion,FigVisualize=True)



















# def marching_cube(prim,epsilon=0,FigVisualize=False,VelocityVisualize = False):
#     """
#     Marching cube algorithm used to discretize the Fermi surface
#     It returns: - kf with dimensions (xyz, position on FS)
#                 - dkf with dimensions (position on FS)
#     """
#     global bandObject
#     # Generate a uniform meshgrid
#     e_3D, _, _, _, kx_a, ky_a, kz_a = dispersion_grid(params["res_xy"],
#         params["res_xy"], params["res_z"])
#     # Use marching cubes to discritize the Fermi surface
#     verts, faces, _, _ = measure.marching_cubes(e_3D,
#             level=epsilon, spacing=(kx_a[1]-kx_a[0],
#                                     ky_a[1]-ky_a[0],
#                                     kz_a[1]-kz_a[0]),
#                                     method='lewiner')
#                                 #---- Shape of verts is: (N_verts, 3)
#                                 #---- Shape of faces is: (N_faces, 3)
#                                 #---- Shape of triangles is: (N_faces, 3, 3)
#                                 #---- Shape of sides is: (N_faces, 2, 3)
#                                 #---- Shape of normal_vecs is: (N_faces, 3)
#                                 #---- Shape of areas is: (N_faces)
#     # Recenter the Fermi surface after Marching Cube in the center of the BZ
#     verts[:,0] = verts[:,0] - kx_a[-1]
#     verts[:,1] = verts[:,1] - ky_a[-1]
#     verts[:,2] = verts[:,2] - kz_a[-1]

#     verts = Fermi_Surface(prim,verts,density_of_cloud = 5,Visualize_quiver = False,savefig = False)


#     triangles = verts[faces]
#     # Calculate areas
#     sides = np.diff(triangles, axis=-2)
#     # vectors that represent the sides of the triangles
#     normal_vecs = np.cross(sides[...,0,:], sides[...,1,:])
#     # cross product of two vectors
#     # of the faces to calculate the areas of the triangles
#     areas = np.linalg.norm(normal_vecs, axis=-1)/2
#     # calculate the area of the triangles
#     # by taking the norm of the cross product vector and divide by 2

#     # Compute weight of each kf in surface integral
#     dkf = np.zeros(len(verts))
#     verts_repeated = faces.flatten() # shape is (3*N_faces)
#     weights = np.repeat(areas/3, 3)  #1/3 for the volume of an irregular triangular prism
#     dkf += np.bincount(verts_repeated, weights)
#     kf = verts.transpose()
#     vz = bandObject.v_3D_func(verts[:,0], verts[:,1], verts[:,2])[2]
#     surface = go.Mesh3d(
#         x=verts[:, 0]/(np.pi / params["a"]),
#         y=verts[:, 1]/(np.pi / params["b"]),
#         z=verts[:, 2]/(np.pi / params["c"]),
#         i=faces[:, 0],
#         j=faces[:, 1],
#         k=faces[:, 2],
#         intensity=vz,
#         colorscale='Plasma',  # You can choose other colormaps here
#         colorbar=dict()
#         )

#     if FigVisualize == True:
#         fig = go.Figure(data=[surface])
#         fig.update_layout(
#             scene=dict(
#                 xaxis=dict(showgrid=False, showticklabels=False, zeroline=False),
#                 yaxis=dict(showgrid=False, showticklabels=False, zeroline=False),
#                 zaxis=dict(showgrid=False, showticklabels=False, zeroline=False)
#             ),
#             margin=dict(l=0, r=0, b=0, t=0)
#         )
#         fig.show()
        
#     if VelocityVisualize ==  True:
#         # Plotly3D_Visualization(verts, faces)
#         layout = go.Layout(
#         title=r'$v_z$ on Fermi Surface',
#         scene=dict(
#             xaxis_title=r'$k_x$',
#             yaxis_title=r'$k_y$',
#             zaxis_title=r'$k_z$'
#             )
#         )

#         fig = go.Figure(data=[surface], layout=layout)
#         fig.show()
#     return kf, dkf

# marching_cube(prim,FigVisualize=True)



