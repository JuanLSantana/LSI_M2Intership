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
from skimage import measure
import plotly.graph_objects as go
import plotly.io as pio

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




# Generate a structured grid in the fractional coordinates


def marching_cube(prim,e,epsilon=0,FigVisualize=False,VelocityVisualize = False):
    """
    Marching cube algorithm used to discretize the Fermi surface
    It returns: - kf with dimensions (xyz, position on FS)
                - dkf with dimensions (position on FS)
    """
    # global bandObject
    # Generate a uniform meshgrid
    # e_3D, _, _, _, kx_a, ky_a, kz_a = dispersion_grid(params["res_xy"],
        # params["res_xy"], params["res_z"])
    
    n = 5  # Number of divisions along each axis
    frac_kx = np.linspace(-0.5, 0.5, n)
    frac_ky = np.linspace(-0.5, 0.5, n)
    frac_kz = np.linspace(-0.5, 0.5, n)
    # frac_kgrid = np.array(np.meshgrid(frac_kx, frac_ky, frac_kz)).T.reshape(-1, 3)
    frac_kgrid = np.array(np.meshgrid(frac_kx,frac_ky,frac_kz))

    prim_BZ = prim.lattice
    cartesian_grid = prim_BZ.get_cartesian_coords(np.array(frac_kgrid).T.reshape(-1,3)).reshape(3,n,n,n)
    


    print("Kgrid shape : ", frac_kgrid.shape)
    print("Cartesian shape : ", frac_kgrid.shape)
    e_3D = e(*cartesian_grid)
    print("Dispersion shape : ", e_3D.shape, "\n Dispersion values : ", e_3D)

    # Use marching cubes to discritize the Fermi surface
    verts, faces, _, _ = measure.marching_cubes(e_3D,
            level=epsilon, spacing=(frac_kx[1]-frac_kx[0],
                                    frac_ky[1]-frac_ky[0],
                                    frac_kz[1]-frac_kz[0]),
                                    method='lewiner')
                                #---- Shape of verts is: (N_verts, 3)
                                #---- Shape of faces is: (N_faces, 3)
                                #---- Shape of triangles is: (N_faces, 3, 3)
                                #---- Shape of sides is: (N_faces, 2, 3)
                                #---- Shape of normal_vecs is: (N_faces, 3)
                                #---- Shape of areas is: (N_faces)
    # Recenter the Fermi surface after Marching Cube in the center of the BZ
    verts[:,0] = verts[:,0] - frac_kx[-1]
    verts[:,1] = verts[:,1] - frac_ky[-1]
    verts[:,2] = verts[:,2] - frac_kz[-1]

    print("Isosurface in fractional space : \n", verts)

    prim_BZ = prim.lattice
    verts = prim_BZ.get_cartesian_coords(verts)
    print("Isosurface in full space : \n", verts)
    verts = Fermi_Surface(prim,verts,density_of_cloud = 5,Visualize_quiver = False,savefig = False)


    triangles = verts[faces]
    # Calculate areas
    sides = np.diff(triangles, axis=-2)
    # vectors that represent the sides of the triangles
    normal_vecs = np.cross(sides[...,0,:], sides[...,1,:])
    # cross product of two vectors
    # of the faces to calculate the areas of the triangles
    areas = np.linalg.norm(normal_vecs, axis=-1)/2
    # calculate the area of the triangles
    # by taking the norm of the cross product vector and divide by 2

    # Compute weight of each kf in surface integral
    dkf = np.zeros(len(verts))
    verts_repeated = faces.flatten() # shape is (3*N_faces)
    weights = np.repeat(areas/3, 3)  #1/3 for the volume of an irregular triangular prism
    dkf += np.bincount(verts_repeated, weights)
    kf = verts.transpose()
    # vz = bandObject.v_3D_func(verts[:,0], verts[:,1], verts[:,2])[2]
    surface = go.Mesh3d(
        x=verts[:, 0],
        y=verts[:, 1],
        z=verts[:, 2],
        i=faces[:, 0],
        j=faces[:, 1],
        k=faces[:, 2],
        # intensity=vz,
        colorscale='Plasma',  # You can choose other colormaps here
        colorbar=dict()
        )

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
        fig.show()
        
    if VelocityVisualize ==  True:
        # Plotly3D_Visualization(verts, faces)
        layout = go.Layout(
        title=r'$v_z$ on Fermi Surface',
        scene=dict(
            xaxis_title=r'$k_x$',
            yaxis_title=r'$k_y$',
            zaxis_title=r'$k_z$'
            )
        )

        fig = go.Figure(data=[surface], layout=layout)
        fig.show()
    return kf, dkf

# Compute energies at each point in the grid
def trial_dispersion(x,y,z):
    return x**2+y**2

# fig = plt.figure()
# ax = fig.add_subplot(111, projection='3d')

cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)

sga = SpacegroupAnalyzer(structure)
prim = sga.get_primitive_standard_structure()

prim_BZ = prim.lattice.get_brillouin_zone()


marching_cube(prim,trial_dispersion,epsilon = 0.3, FigVisualize=True)
