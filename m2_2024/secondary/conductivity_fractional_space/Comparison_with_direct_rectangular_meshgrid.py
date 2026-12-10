import numpy as np
from scipy.constants import pi
from scipy.spatial import Delaunay, ConvexHull
import scipy.integrate as integrate
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.core.operations import SymmOp
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay
import time
import pickle

# Plotting the surface
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')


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

def fermi_surface(cif_file,e,epsilon,density_points = 30,Visualize = False,Visualize_fracspace=False,MeasureExecTime=False,translate=True):
    """
    Marching cubes algorithm

    Inputs :
    cif_file -> a string containing the location of the cif file to construct the Brillouin Zone
    e -> The dispersion we are interested in
    epsilon -> energy level for marching cubes
    density of points -> The number of points per dimension of the grid in fractional space. Could be res_xy or res_z in the future
    Visualize -> Visualization of the points conforming the surface in reciprocal space
    Visualize_fracspace -> Visualization of the isoenergy points in fractional space


    Output : 
    verts -> The points calculated by marching cubes to belong to the FS in reciprocal space    
    """

    if MeasureExecTime:
        times = []
        start_time = time.time()



    cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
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
    
    if MeasureExecTime:
        times += [time.time()-start_time]
        print("Evaluation of dispersion in frac_grid : ", time.time()-start_time, " s")
        start_time = time.time()

    # Marching cubes in fractional space
    verts, faces, _, _ = marching_cubes(eps,
            level=epsilon, spacing=(frac_kx[1]-frac_kx[0],
                                    frac_ky[1]-frac_ky[0],
                                    frac_kz[1]-frac_kz[0]),
                                    method='lewiner')
    
    if MeasureExecTime:
        times += [time.time()-start_time]
        print("Marching cubes in frac_grid : ", time.time()-start_time, " s")
        start_time = time.time()
    # Recenter the Fermi surface after Marching Cube in the center of the fractional space BZ
    verts[:,0] = verts[:,0] - frac_kx[-1]
    verts[:,1] = verts[:,1] - frac_ky[-1]
    verts[:,2] = verts[:,2] - frac_kz[-1]

    if translate:
        # Translation of vertices to reciprocal space
        verts = np.matmul(verts,prim_basis)
        verts = translatation_to_1stBZ(prim,verts)
        if MeasureExecTime:
            times += [time.time()-start_time]
            print("Translation of FS to in reciprocal space : ", time.time() -start_time, " s")
            start_time = time.time()
    if Visualize:
        # Visualization of points and BZ in the reciprocal space
        # fig = plt.figure()
        # ax = fig.add_subplot(111, projection='3d')
        
        prim_BZ = prim.lattice.get_brillouin_zone()
        print_BZ(ax,prim_BZ)
        
        ax.scatter(verts[:,0],verts[:,1],verts[:,2],c = "r",alpha = 0.2,s=0.5)
        ax.view_init(elev=40, azim=45)
        ax.set_xlim([-1.5,1.5])
        ax.set_ylim([-1.5,1.5])
        ax.set_zlim([-1.5,1.5])
        
        ax.set_xlabel(r"k$_x$")
        ax.set_ylabel(r"k$_y$")
        ax.set_zlabel(r"k$_z$")
        # plt.show()
        # fig.savefig("FS_demonstration.pdf")
        if MeasureExecTime:
            times += [time.time()-start_time]
            print("Visualization reciprocal space : ", time.time()-start_time, " s")
            start_time = time.time()
    if Visualize_fracspace:
        
        #Visualization of points and BZ in fractional space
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

        # plt.show()

    if translate:
        return verts
    else:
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

        return verts, np.sum(dkf)

def PdCoO2_dispersion(kx,ky,kz):
    """
    Simple dispersion from ARPES
    """
    energy_scale = -789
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

def Trial_dispersion(x,y,z):
    return x**2+y**2+z**2

def fermi_surface_area_fromConvexHull(FS,Visualize = False,MeasureExecTime = False):
    """
    Calculates the area of a surface given by a set of points FS.
    The integrand function can be change to integrate any function over this surface
    Up to now, it only considers cylindrical surfaces with no cuts on other surfaces of the BZ, only in the kz planes    
    

    Input :
    FS -> Set of points (coming from marching cubes) defining the surface


    Output :
    total_integral -> Integral over the surface
    """
    start_time = time.time()
    times = []
    # Compute the Convex Hull -> minimal surface that wraps around a set of points
    hull = ConvexHull(FS)
    if MeasureExecTime:
        times += [time.time()-start_time]
        print("Triangulation took: ", time.time()-start_time, " s")
        start_time = time.time()
    # Numerical Integration over the Surface
    # Define the function to integrate, for example, f(x, y, z) = 1 (surface area), could be the velocities
    def integrand(x, y, z):
        return 1  # Replace with your actual integrand

    # Function to compute the area of a triangle
    def triangle_area(triangle):
        a = triangle[1] - triangle[0]
        b = triangle[2] - triangle[0]
        return np.linalg.norm(np.cross(a, b)) / 2

    # Filter criteria for top and bottom planes -> Convex hull generates surfaces at the top and bottom of the cylinder, which should not account for the Fermi surface integration. This criteria makes so that they are not taken into consideration when integrating. This means we do miss the points exaclty in the surface. In the near future we could add integration over a curve defined by joining these points and add it to the integral 
    top_plane_z = FS[:, 2].max() * 0.99
    bottom_plane_z = FS[:, 2].min() * 0.99

    # Integrate over the surface, excluding unwanted triangles
    total_integral = 0
    for simplex in hull.simplices:
        z_coords = FS[simplex, 2]
        if np.all(z_coords > top_plane_z) or np.all(z_coords < bottom_plane_z):
            continue  # Skip unwanted triangles
        triangle = FS[simplex]
        area = triangle_area(triangle)
        integral = area * integrand(*triangle.mean(axis=0))
        total_integral += integral
    if MeasureExecTime:
        times += [time.time()-start_time]
        print("Integration took: ", time.time()-start_time, " s")
        start_time = time.time()
    # print("Total Integral over the Filtered Surface:", total_integral)

    if Visualize:
        # Plotting the FS and Triangles
        # fig = plt.figure()
        # ax = fig.add_subplot(111, projection='3d')

        # Plot the FS
        ax.scatter(FS[:, 0], FS[:, 1], FS[:, 2], color='blue', s=10)

        # Plot all triangles, but we'll visually differentiate filtered ones
        for simplex in hull.simplices:
            triangle = FS[simplex]
            z_coords = FS[simplex, 2]
            if np.all(z_coords > top_plane_z) or np.all(z_coords < bottom_plane_z):
                ax.add_collection3d(Poly3DCollection([triangle], alpha=0.1, edgecolor='r'))  # Filtered (unwanted) triangles in red
            else:
                ax.add_collection3d(Poly3DCollection([triangle], alpha=0.25, edgecolor='k'))  # Valid triangles
        if MeasureExecTime:
            times += [time.time()-start_time]
            print("Visualization took: ", time.time()-start_time, " s")
            start_time = time.time()

        cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
        structure = Structure.from_file(cif_file)

        sga = SpacegroupAnalyzer(structure)
        prim = sga.get_primitive_standard_structure()
        prim_BZ = prim.lattice.get_brillouin_zone()
        print_BZ(ax,prim_BZ,alpha=0.1)
        # Set plot labels
        ax.set_xlabel('X')
        ax.set_ylabel('Y')
        ax.set_zlabel('Z')
        ax.set_title('Convex Hull of 3D Cylinder Points with Filtered Integration')

        # plt.show()
    return total_integral

# Calculation of surfacce area inside reciprocal space once it is translated back to the FBZ
def marching_cubes_ConvexHull(cif_file,e,epsilon,density_of_points = 30, Visualize=False,translate=True):
    if translate:
        fs = fermi_surface(cif_file,e,epsilon,density_points=density_of_points,Visualize=False,MeasureExecTime=False)
        area = fermi_surface_area_fromConvexHull(fs,Visualize=Visualize,MeasureExecTime=False)
        return fs, area
    else:
        fs, area = fermi_surface(cif_file,e,epsilon,density_points=density_of_points,Visualize=False,MeasureExecTime=False, translate = False,Visualize_fracspace=Visualize)
        return fs, area
def direct_marching_cubes(cif_file,e,epsilon,res_xy=30,res_z=30, Visualize = False):
    sga = SpacegroupAnalyzer(Structure.from_file(cif_file))
    prim = sga.get_primitive_standard_structure()
    # a = prim.lattice.a
    # b = prim.lattice.b
    c = prim.lattice.c
    a = 2.86
    b = 2.86
    # c = 17.87

    kx = np.linspace(-np.pi/a,np.pi/a,res_xy)
    ky = np.linspace(-np.pi/b,np.pi/b,res_xy)
    kz = np.linspace(-np.pi/c,np.pi/c,res_z)

    # print(np.max(kx),np.max(ky),np.max(kz))

    kgrid = np.meshgrid(kx,ky,kz)

    e_3D = e(*kgrid)

    verts, faces, _,_ = marching_cubes(e_3D,level=epsilon, spacing=(kx[1]-kx[0],ky[1]-ky[0],kz[1]-kz[0]),method='lewiner')

    # Recenter the Fermi surface after Marching Cube in the center of the fractional space BZ
    verts[:,0] = verts[:,0] - kx[-1]
    verts[:,1] = verts[:,1] - ky[-1]
    verts[:,2] = verts[:,2] - kz[-1]

    if Visualize:


        # Create a Poly3DCollection from the vertices and faces
        mesh = Poly3DCollection(verts[faces])
        mesh.set_edgecolor('k')
        print_BZ(ax,prim.lattice.get_brillouin_zone(),alpha=.1)
        ax.add_collection3d(mesh)
        # plot_cube_faces(ax)

        ax.set_xlim(-1.5, 1.5)
        ax.set_ylim(-1.5, 1.5)
        ax.set_zlim(-1.5, 1.5)
        # plt.show()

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

    return verts, np.sum(dkf)

cif_file = "cif_files\CoPdO2_Prim_Cell.cif"

_, area_cv = marching_cubes_ConvexHull(cif_file,PdCoO2_dispersion,0.1,density_of_points=20,Visualize=True,translate = False)
_, area_mc = direct_marching_cubes(cif_file,PdCoO2_dispersion,0.1,res_xy=20,res_z=20,Visualize=True)

print(" Area comparison : \n By Marching cubes : ", area_mc, "\n By ConvexHull : ", area_cv)
print(area_cv/area_mc)
plt.show()

# ## Investigating if the ratio of the areas is always the same:
# def comparison(n,func):
#     ratio = []
#     CV = []
#     MC = []
#     # r = np.linspace(-1000,1000,5)
#     r = [0.1,0.2,0.3,0.4,0.5,1,1.5]
#     # print("Density of points : \n", n, "\n")
#     for radius in r:
#         _, area_cv = marching_cubes_ConvexHull(cif_file,func,radius,n,Visualize=False,translate=False)
#         CV += [area_cv]
#         print(area_cv)
#         _, area_mc  = direct_marching_cubes(cif_file,func,radius,n,Visualize=False)
#         MC += [area_mc]
#         print(area_mc)
#         ratio += [area_mc/area_cv]

#         # print("Ratio of the areas : \n", ratio[-1], "\n")

#     return r, CV, MC, ratio
# densities = [100]
# fig, ax = plt.subplots(figsize = (5,4))
# start_time = time.time()
# CV = []
# MC = []
# Ratio = []
# for n in densities:  
#     r, cv, mc, ratio = comparison(n,Trial_dispersion)
#     # CV += [cv[0]]
#     # MC += [mc[0]]
#     # Ratio += [ratio[0]]
#     # ax.plot(r,ratio,marker = "D",ls = "-", label = " densitiy : " +str(n))
#     ax.plot(r,cv,marker = "D",ls = "-", label = "ConvexHull")
#     ax.plot(r,mc,marker = "D",ls = "-", label = "Marching Cobes")
# ax.plot(r,4*np.pi*np.array(r)**2,ls="--", label = "Sphere area")

# ax.set_ylabel("Area")
# ax.set_xlabel("Radius of the sphere")
# ax.legend()
# print("Total time : ", time.time()-start_time)
# plt.show()
