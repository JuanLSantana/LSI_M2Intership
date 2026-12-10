import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt

from scipy.spatial import Delaunay, ConvexHull
import scipy.integrate as integrate
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.core.operations import SymmOp
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay

def fs_from_transport_package(mat):
    if mat == 'NdLSCO':
        params = {
            "band_name": "Nd-LSCO",
            "a": 3.75,
            "b": 3.75,
            "c": 13.2,
            "energy_scale": 190,
            "band_params":{"mu":-0.82439881, "t": 1, "tp":-0.13642799, "tpp":0.06816836, "tz":0.06512192},
            "res_xy": 20,
            "res_z": 7,
            "N_time": 1000,
            "Bamp": 45,
            "gamma_0": 15,
            "gamma_k": 75,
            "power": 12,
            }        
    elif mat == 'NCCO':
        params = {
        "band_name": "NCCO",
        "a": 3.94,
        "b": 3.94,
        "c": 12.05,
        "energy_scale": 420,
        "band_params":{"mu":0.11,
                       "t": 1,
                       "tp":-0.19,
                       "tpp":0.095,
                       "tppp":0.02,
                       "tz":-0.02,
                       "tzp":-0.025,
                       "tzpp":0.005},
        "res_xy": 30,
        "res_z": 30,
        "gamma_0": 5,
        "gamma_k": 0,
        "power": 12,
        'Bamp' : 0,
        "e_xy": "- 2*t*(cos(a*kx) + cos(b*ky))" +\
                      "- 4*tp*cos(a*kx)*cos(b*ky)" +\
                      "- 2*tpp*(cos(2*a*kx) + cos(2*b*ky))" +\
                      "- 4*tppp*(cos(2*a*kx)*cos(b*ky) + cos(a*kx)*cos(2*b*ky))",
        "e_z": "- 2*tz*(cos(a*kx) - cos(b*ky))**2*cos(c*kz/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                     "+ 2*tzp*sin(a*kx/2)*sin(b*ky/2)*cos(a*kx/2)*cos(b*ky/2)" +\
                     "+ 1*tzpp*(sin(2*a*kx) + sin(2*b*ky))*cos(a*kx/2)*cos(b*ky/2)",
        }
    ## Create Bandstructure object
    bandObject = BandStructure(**params)
    bandObject.runBandStructure(printDoping=False)
    bandObject.figDiscretizeFS3D()

    condObject = Conductivity(bandObject, **params)
    condObject.runTransport()
    sigma = condObject.sigma

    return sigma


def NdLSCO_dispersion(kx,ky,kz):
    a =  3.75
    b =  3.75
    c =  13.2
    energy_scale = 160
    
    t =  energy_scale
    mu = -0.82439881*t
    tp = -0.13642799*t
    tpp = 0.06816836*t
    tz = 0.06512192*t

    return - mu - 2*t*(np.cos(a*kx) + np.cos(b*ky)) - 4*tp*np.cos(a*kx)*np.cos(b*ky) - 2*tpp*(np.cos(2*a*kx) + np.cos(2*b*ky)) - 2*tz*(np.cos(a*kx)  - np.cos(b*ky))**2*np.cos(a*kx/2)*np.cos(b*ky/2)*np.cos(c*kz/2)



def PdCoO2_dispersion(kx,ky,kz):
    """
    Simple dispersion from ARPES
    """
    energy_scale = -789
    
    t = energy_scale  #'t' : 1.0 ,
    mu = 0 # 0.75*np.abs(t)#"mu":-0.35,
    tp = 0.192/(energy_scale*1e-3)*t   #'tp' : -0.044344122151911115 ,
    tpp = 0.4/(energy_scale*1e-3)*t  #'tpp' : -0.1325595408156171 ,
    tppp =  0#0.0020714352142975996 ,
    tz = 0.001*t
    a = 2.86
    b = 2.86
    c = 17.87
    return mu + t*(2*np.cos(np.sqrt(3)/2*a*kx)*np.cos(1/2*b*ky) + np.cos(b*ky)) + tp*(2*np.cos(np.sqrt(3)/2*a*kx)*np.cos(3/2*b*ky) + np.cos(np.sqrt(3)*a*kx)) + tpp + tz

def NCCO_dispersion(kx,ky,kz):
    a =  3.94
    b =  3.94
    c =  12.05

    energy_scale= 420
    t= energy_scale
    mu=0.11*t
    tp=-0.19*t
    tpp=0.095*t
    tppp=0.02*t
    tz=-0.02*t
    tzp=-0.025*t
    tzpp=0.005*t

    e_xy = - 2*t*(np.cos(a*kx) + np.cos(b*ky)) - 4*tp*np.cos(a*kx)*np.cos(b*ky) - 2*tpp*(np.cos(2*a*kx) + np.cos(2*b*ky)) - 4*tppp*(np.cos(2*a*kx)*np.cos(b*ky) + np.cos(a*kx)*np.cos(2*b*ky))
    e_z = - 2*tz*(np.cos(a*kx) - np.cos(b*ky))**2*np.cos(c*kz/2)*np.cos(a*kx/2)*np.cos(b*ky/2) + 2*tzp*np.sin(a*kx/2)*np.sin(b*ky/2)*np.cos(a*kx/2)*np.cos(b*ky/2) + 1*tzpp*(np.sin(2*a*kx) + np.sin(2*b*ky))*np.cos(a*kx/2)*np.cos(b*ky/2)

    return mu + e_xy + e_z



def generate_equidistant_points(point1, point2, density):

    """

    Interpolates linearly between two points and add a number of points in between equal to density
    
    """

    # Convert points to numpy arrays for easier manipulation
    p1 = np.array(point1)
    p2 = np.array(point2)
    
    # Generate linearly spaced numbers between 0 and 1
    t_values = np.linspace(0, 1, density + 2)  # +2 to include the endpoints
    
    # Interpolate points
    points = [p1 + t * (p2 - p1) for t in t_values]
    
    return points

def generate_point_cloud(BZ,n_points = 5):

    """
    Generates a point of clouds to produce the Delaunay object. 
    BZ must be a SpacegroupAnalizer.get_primitive_standard_structure.lattice.get_brillouin_zone() object
    
    """

    vertices_BZ = np.concatenate(BZ)
    # vertices_BZ=BZ
    cloud = []
    for i, v_i in enumerate(vertices_BZ):
        for j , v_j in enumerate(vertices_BZ):
            if not(i == j):
                cloud += [generate_equidistant_points(v_i,v_j,n_points)]
    return np.concatenate(cloud)

def plot_cube_faces(ax):

    """
    This function plots a cube in axis ax. Used to plot the BZ in fractional space
    """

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

def print_BZ(ax, BZ,color = "k", alpha = 0.3):
    """
    Prints the Brillouin Zone in the axis ax.
    BZ must be a SpacegroupAnalizer.get_primitive_standard_structure.lattice.get_brillouin_zone() object
    
    """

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

    """
    Translation vectors G(n1,n2,n3) = n1a* + n2b* + n3c*, where {a*,b*,c*} ar the reciprocal lattice vectors

    Output : 
    sorted_combined : An array of all posible combinations (n1,n2,n3)
    
    """

    # Define the ranges for n1, n2, and n3
    n1_range = [-4,-3,-2,-1,0,1,2,3,4]
    n2_range = [-4,-3,-2,-1,0,1,2,3,4]
    n3_range = [-4,-3,-2,-1,0,1,2,3,4]

    # Create a meshgrid for the ranges
    n1, n2, n3 = np.meshgrid(n1_range, n2_range, n3_range, indexing='ij')

    # Stack the meshgrid arrays and reshape
    combined = np.stack((n1, n2, n3), axis=-1).reshape(-1, 3)

    modulus = np.linalg.norm(combined, axis=1)

    # Sort the array based on the modulus
    sorted_indices = np.argsort(modulus)
    sorted_combined = combined[sorted_indices]
    return sorted_combined

def translatation_to_1stBZ(prim,k_points,density_of_cloud = 5):
    """
    This function translates an arbitrary set of points k_points to the 1st Brillouin Zone (BZ) defined by the prim parameter
    
    Inputs :
    prim -> This is a SpacegroupAnalizer.get_primitive_standard_structure object. We obtain the BZ boundaries and the reciprocal lattice matrix from here.
    k_points -> Set of points to translate
    density_of_cloud -> Parameter that set the precision with which the BZ is investigated (goes into the cloud of points generating the Delaunay object). 5 is enough generally.

    Output:
    FS -> Translated set of points
    
    """



    primBZ = prim.lattice.get_brillouin_zone()
    RL_basis = prim.lattice.reciprocal_lattice.matrix
    
    G_vectors = get_Gvectors()

    initial_n_points = len(k_points)

    FS = np.empty((0,3))

    cloud = []
    for i, bz in enumerate(G_vectors):
        """
        For all combinations of n1, n2, n3, i.e. for all BZ's, calculates which points are inside, translates them back to the first using G(n1,n2,n3), and removes them from the set of points k_points. Continues until there are no points left. Stores the translated points into an array FS

        """


        bz_vertices = []

        for vertex in primBZ:
            bz_vertices.append(vertex + np.dot(RL_basis.T,bz)) ## All vertices of the new displaced BZ
        
        #~~~~~~~~~Trying to make it faster~~~~~~~~~~~~~~~~~~~~
        # flattened_list = [array for sublist in primBZ for array in sublist]
        # bz_vertices = flattened_list + np.dot(RL_basis.T,bz) #!!! ATTENTION, if you do this, remove the concatenate inside the generate_point_cloud() function !!!!!!!!!!

        ## I think it makes it slower...
        #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        if k_points.size == 0:
            break
        # print("\n Current Bz under investigation :", bz,"\n")
        
        cloud = generate_point_cloud(bz_vertices,n_points = density_of_cloud)
        # print("cloud translated \n")
        # print(cloud)
        new_bz = Delaunay(np.array(cloud)) ## Generates the space where points must lie

        is_inside_newBZ = new_bz.find_simplex(k_points) >= 0
        # print("New mask :  \n", is_inside_newBZ)

        new_FS = k_points[is_inside_newBZ]-np.dot(RL_basis.T,bz)
        
        FS = np.concatenate((FS,new_FS))
        # print("New FS : \n", FS)

        not_inside = np.array([not(el) for el in is_inside_newBZ])
        k_points = k_points[not_inside]

        # print("Remaining points for investigation : \n", len(k_points), "/",initial_n_points)

    return FS

def fermi_surface(cif_file,e,epsilon,density_points = 30,Visualize = False,rotate=False,translate=True):
    """
    Marching cubes algorithm

    Inputs :
    cif_file -> a string containing the location of the cif file to construct the Brillouin Zone
    e -> The dispersion we are interested in
    epsilon -> energy level for marching cubes
    density of points -> The number of points per dimension of the grid in fractional space. Could be res_xy or res_z in the future
    Visualize -> Visualization of the points conforming the surface in reciprocal space
    rotate -> rotation from fractional space to reciprocal space
    translate -> translation back to the first BZ


    Output : 
    verts -> The points calculated by marching cubes to belong to the FS in reciprocal space    
    """

    cif_file = cif_file
    structure = Structure.from_file(cif_file)

    sga = SpacegroupAnalyzer(structure)
    prim = sga.get_primitive_standard_structure()
    
    reciprocal_lattice = prim.lattice.reciprocal_lattice
    prim_basis = reciprocal_lattice.matrix

    # Fractional space grid
    n = density_points
    frac_kx = np.linspace(-0.5, 0.5, n)
    frac_ky = np.linspace(-0.5, 0.5, n)
    frac_kz = np.linspace(-0.5, 0.5, n)
    frac_kgrid = np.array(np.meshgrid(frac_kx, frac_ky, frac_kz))
    

    #!!!!!!!!!!! Important step here, which I don't understand. We must rotate the axis of the reciprocal basis by 90 degrees here if we want to achieve the correct surface. This is true for every dispersion. Maybe the Brillouin Zone is not well defined by pymatgen, or the reciprocal lattice vector are exchanged, or the transformation is not straightforward somehow. Still don't understand !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    def R(theta):
        theta = np.radians(theta)
        return [[np.cos(theta),-np.sin(theta),0],[np.sin(theta),np.cos(theta),0],[0,0,1]]
    
    cart_kgrid = np.matmul(np.matmul(prim_basis,R(90)).T,frac_kgrid.reshape(3,-1)).reshape(3,n,n,n) # Traslation to reciprocal space plus reshape to the form of a meshgrid again
    #!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    eps = e(*cart_kgrid) # Evaluation in reciprocal space

    # Marching cubes in fractional space
    verts, faces, _, _ = marching_cubes(eps,
            level=epsilon, spacing=(frac_kx[1]-frac_kx[0],
                                    frac_ky[1]-frac_ky[0],
                                    frac_kz[1]-frac_kz[0]),
                                    method='lewiner')

    # Recenter the Fermi surface after Marching Cube in the center of the fractional space BZ
    verts[:,0] = verts[:,0] - frac_kx[-1]
    verts[:,1] = verts[:,1] - frac_ky[-1]
    verts[:,2] = verts[:,2] - frac_kz[-1]

    if rotate:
        # Translation of vertices to reciprocal space
        verts = np.matmul(verts,prim_basis)
        if translate:
            verts = translatation_to_1stBZ(prim,verts)

    if Visualize:
        # Visualization of points and BZ in the reciprocal space
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')
        
        if rotate:
            prim_BZ = prim.lattice.get_brillouin_zone()
            print_BZ(ax,prim_BZ)
            ax.set_xlim([-1,1])
            ax.set_ylim([-1,1])
            ax.set_zlim([-1,1])
        else:
            plot_cube_faces(ax)
            ax.set_xlim([-0.7,0.7])
            ax.set_ylim([-0.7,0.7])
            ax.set_zlim([-0.7,0.7])
        
        ax.scatter(verts[:,0],verts[:,1],verts[:,2],c = "r",alpha = 0.4,s=0.5)
        ax.view_init(elev=40, azim=45)
        if not(translate):
            mesh = Poly3DCollection(verts[faces])
            mesh.set_edgecolor('k')
            ax.add_collection3d(mesh)

        
        ax.set_xlabel(r"k$_x$")
        ax.set_ylabel(r"k$_y$")
        ax.set_zlabel(r"k$_z$")
        plt.show()
        # fig.savefig("FS_demonstration.pdf")
        


    return verts, faces

# cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
cif_file = "Mapping_to_cube_and_back_approach/Calculating_Conductivity_in_fractional_space/LaNdCuO4.cif"
# cif_file = "Mapping_to_cube_and_back_approach/Calculating_Conductivity_in_fractional_space/Nd2CuO4.cif"


sigma = fs_from_transport_package('NCCO')
print(sigma)
# fermi_surface(cif_file,NdLSCO_dispersion,0,density_points=20,Visualize=True,rotate=True,translate=True)