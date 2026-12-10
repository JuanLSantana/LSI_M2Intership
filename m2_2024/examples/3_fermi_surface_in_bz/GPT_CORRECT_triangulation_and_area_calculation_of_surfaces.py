#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%5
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
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
print("Correct generation of the surface but generates surface over the cilinder caps which are wrong -> Results in over estimation of the surface area.")
# Step 1: Generate or Load 3D Points
# Example: Generating random points on a sphere
num_points = 200
theta = np.random.rand(num_points) * 2 * np.pi
phi = np.random.rand(num_points) * np.pi
r = 1  # radius of the sphere
h = np.random.rand(num_points)

### Sphere
# x = r * np.sin(phi) * np.cos(theta)
# y = r * np.sin(phi) * np.sin(theta)
# z = r * np.cos(phi)

### Cilinder
x = r*np.cos(theta)
y = r*np.sin(theta)
z = h



points = np.vstack((x, y, z)).T

# # Step 2: Triangulate the Points
# tri = Delaunay(points)

# # Step 3: Define the Surface
# triangles = points[tri.simplices]

# Step 2: Compute the Convex Hull
hull = ConvexHull(points)

# Step 3: Define the Surface using the Convex Hull
triangles = points[hull.simplices]






# Step 4: Numerical Integration over the Surface
# Define the function to integrate, for example, f(x, y, z) = 1 (surface area)
def integrand(x, y, z):
    return 1  # Replace with your actual integrand

# Function to compute the area of a triangle
def triangle_area(triangle):
    # Vectors of two sides of the triangle
    a = triangle[1] - triangle[0]
    b = triangle[2] - triangle[0]
    # Area of the triangle (half of the cross product norm)
    return np.linalg.norm(np.cross(a, b)) / 2

# Integrate over the surface
total_integral = 0
for triangle in triangles:
    area = triangle_area(triangle)
    # Assuming integrand is constant over the triangle for simplicity
    integral = area * integrand(*triangle.mean(axis=0))
    total_integral += integral


# print("Expected area: ", 4*pi*r**2) #Sphere
print("Expected area: ", 2*pi*r*(np.max(h)-np.min(h))) #Cilinder
print("Total Integral over the Surface:", total_integral)

# Plotting the Points and Triangles
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

# Plot the points
ax.scatter(points[:, 0], points[:, 1], points[:, 2], color='blue', s=10)

# Plot the triangles
for simplex in hull.simplices:
    triangle = points[simplex]
    ax.add_collection3d(Poly3DCollection([triangle], alpha=0.25, edgecolor='k'))

# Set plot labels
ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')
ax.set_title('Delaunay Triangulation of 3D Points')

# plt.show()
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%555
print("\n Trying to fix the cap problem \n ")
def generate_cylinder_points(radius, height_half, num_points_radius, num_points_height):
    theta = np.linspace(0, 2 * np.pi, num_points_radius)
    z = np.linspace(-height_half, height_half, num_points_height)
    theta, z = np.meshgrid(theta, z)
    x = radius * np.cos(theta).flatten()
    y = radius * np.sin(theta).flatten()
    z = z.flatten()
    return np.vstack((x, y, z)).T

def generate_rd_pts_in_cylinder(r,h,num_pt):
    # num_points = 200
    theta = np.random.rand(num_pt) * 2 * np.pi
    phi = np.random.rand(num_pt) * np.pi
    r = 1  # radius of the sphere
    h = np.random.rand(num_pt)
    
    ### Sphere
    # x = r * np.sin(phi) * np.cos(theta)
    # y = r * np.sin(phi) * np.sin(theta)
    # z = r * np.cos(phi)
    
    ### Cilinder
    x = r*np.cos(theta)
    y = r*np.sin(theta)
    z = h
    return np.vstack((x, y, z)).T

radius = 1
height = 0.5
points = generate_cylinder_points(radius=radius, height_half=height, num_points_radius=100, num_points_height=100)
# points = generate_rd_pts_in_cylinder(radius,height,200)


# Step 2: Compute the Convex Hull
hull = ConvexHull(points)

# Step 3: Filter out unwanted triangles
# We assume a threshold to filter points that lie approximately in the top or bottom planes
top_plane_z = points[:, 2].max() * 0.99
bottom_plane_z = points[:, 2].min() * 0.99

filtered_simplices = []
for simplex in hull.simplices:
    z_coords = points[simplex, 2]
    if not (np.all(z_coords > top_plane_z) or np.all(z_coords < bottom_plane_z)):
        filtered_simplices.append(simplex)

filtered_simplices = np.array(filtered_simplices)

# Step 4: Numerical Integration over the Surface (if needed)
# Define the function to integrate, for example, f(x, y, z) = 1 (surface area)
def integrand(x, y, z):
    return 1  # Replace with your actual integrand

# Function to compute the area of a triangle
def triangle_area(triangle):
    a = triangle[1] - triangle[0]
    b = triangle[2] - triangle[0]
    return np.linalg.norm(np.cross(a, b)) / 2

# Integrate over the filtered surface
total_integral = 0
for simplex in filtered_simplices:
    triangle = points[simplex]
    area = triangle_area(triangle)
    integral = area * integrand(*triangle.mean(axis=0))
    total_integral += integral

print("Expected area: ", 2*pi*radius*2*height) #Cilinder
print("Total Integral over the Filtered Surface:", total_integral)

# Plotting the Points and Filtered Triangles
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

# Plot the points
ax.scatter(points[:, 0], points[:, 1], points[:, 2], color='blue', s=10)

# Plot the filtered triangles
for simplex in filtered_simplices:
    triangle = points[simplex]
    ax.add_collection3d(Poly3DCollection([triangle], alpha=0.25, edgecolor='k'))

# Set plot labels
ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')
ax.set_title('Filtered Convex Hull of 3D Cylinder Points')

# plt.show()
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%55555
print("\n Here, we don't touch the triangulation, we just don't take the unwanted planes into account when integrating :")

import numpy as np
from scipy.spatial import ConvexHull
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

# Step 1: Generate or Load 3D Points (Cylinder)
def generate_cylinder_points(radius, height, num_points_radius, num_points_height):
    theta = np.linspace(0, 2 * np.pi, num_points_radius)
    z = np.linspace(-height, height, num_points_height)
    theta, z = np.meshgrid(theta, z)
    x = radius * np.cos(theta).flatten()
    y = radius * np.sin(theta).flatten()
    z = z.flatten()
    return np.vstack((x, y, z)).T
r = 1
h = 0.5
points = generate_cylinder_points(radius=r, height=h, num_points_radius=30, num_points_height=30)

# Step 2: Compute the Convex Hull
hull = ConvexHull(points)

# Step 3: Define the Surface using the Convex Hull
triangles = points[hull.simplices]

# Step 4: Numerical Integration over the Surface
# Define the function to integrate, for example, f(x, y, z) = 1 (surface area)
def integrand(x, y, z):
    return 1  # Replace with your actual integrand

# Function to compute the area of a triangle
def triangle_area(triangle):
    a = triangle[1] - triangle[0]
    b = triangle[2] - triangle[0]
    return np.linalg.norm(np.cross(a, b)) / 2

# Filter criteria for top and bottom planes
top_plane_z = points[:, 2].max() * 0.95
bottom_plane_z = points[:, 2].min() * 0.95

# Integrate over the surface, excluding unwanted triangles
total_integral = 0
for simplex in hull.simplices:
    z_coords = points[simplex, 2]
    if np.all(z_coords > top_plane_z) or np.all(z_coords < bottom_plane_z):
        continue  # Skip unwanted triangles
    triangle = points[simplex]
    area = triangle_area(triangle)
    integral = area * integrand(*triangle.mean(axis=0))
    total_integral += integral

print("Expected area: ", 2*pi*r*2*h) #Cilinder
print("Total Integral over the Filtered Surface:", total_integral)

# Plotting the Points and Triangles
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

# Plot the points
ax.scatter(points[:, 0], points[:, 1], points[:, 2], color='blue', s=10)

# Plot all triangles, but we'll visually differentiate filtered ones
for simplex in hull.simplices:
    triangle = points[simplex]
    z_coords = points[simplex, 2]
    if np.all(z_coords > top_plane_z) or np.all(z_coords < bottom_plane_z):
        ax.add_collection3d(Poly3DCollection([triangle], alpha=0.1, edgecolor='r'))  # Filtered (unwanted) triangles in red
    else:
        ax.add_collection3d(Poly3DCollection([triangle], alpha=0.25, edgecolor='k'))  # Valid triangles

# Set plot labels
ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')
ax.set_title('Convex Hull of 3D Cylinder Points with Filtered Integration')

# plt.show()

print("This is starting somewhere, valuable for PdCoO2 for example, or other materials which only cut the BZ in the kz planes")

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%5
print("\n Application to PdCoO2 : \n")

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
    # vertices_BZ=BZ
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

#||||||||||| Attention this was the old Fermi_surface function, the name was modified |||||||||||||||||1
def translatation_to_1stBZ(prim,k_points,density_of_cloud = 5,Visualize_quiver = False,savefig =False):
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

        #~~~~~~~~~Trying to make it faster~~~~~~~~~~~~~~~~~~~~
        # flattened_list = [array for sublist in primBZ for array in sublist]
        # bz_vertices = flattened_list + np.dot(RL_basis.T,bz) #!!! ATTENTION, if you do this, remove the concatenate inside the generate_point_cloud() function !!!!!!!!!!

        ## I think it makes it slower...
        #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        if k_points.size == 0:
            break
        print("\n Current Bz under investigation :", bz,"\n")
        
        cloud = generate_point_cloud(bz_vertices,n_points = density_of_cloud)
        print("cloud translated \n")
        # print(cloud)
        new_bz = Delaunay(np.array(cloud))

        is_inside_newBZ = new_bz.find_simplex(k_points) >= 0
        # print("New mask :  \n", is_inside_newBZ)

        new_FS = k_points[is_inside_newBZ]-np.dot(RL_basis.T,bz)
        
        if Visualize_quiver:
            fig = plt.figure()
            ax = fig.add_subplot(111, projection='3d')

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

    # verts = reciprocal_lattice.get_cartesian_coords(verts)
    verts = np.matmul(verts,prim_basis)
    verts = translatation_to_1stBZ(prim,verts,Visualize_quiver=False)

    if Visualize:
        
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')
        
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


    return verts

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


cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
# FS = fermi_surface(cif_file,PdCoO2_dispersion,0,density_points=100,Visualize=False,Visualize_fracspace=False)


def Fermi_surface_area(FS,Visualize = False):
    # Step 2: Compute the Convex Hull
    hull = ConvexHull(FS)

    # Step 3: Define the Surface using the Convex Hull
    # triangles = FS[hull.simplices]

    # Step 4: Numerical Integration over the Surface
    # Define the function to integrate, for example, f(x, y, z) = 1 (surface area)
    def integrand(x, y, z):
        return 1  # Replace with your actual integrand

    # Function to compute the area of a triangle
    def triangle_area(triangle):
        a = triangle[1] - triangle[0]
        b = triangle[2] - triangle[0]
        return np.linalg.norm(np.cross(a, b)) / 2

    # Filter criteria for top and bottom planes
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

    # print("Expected area: ", 2*pi*r*2*h) #Cilinder
    print("Total Integral over the Filtered Surface:", total_integral)

    if Visualize:
        # Plotting the FS and Triangles
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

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

        # Set plot labels
        ax.set_xlabel('X')
        ax.set_ylabel('Y')
        ax.set_zlabel('Z')
        ax.set_title('Convex Hull of 3D Cylinder Points with Filtered Integration')

        plt.show()
    return total_integral


# %%
print("Investigation on resources : ")

n_points = [10,50,100,150,200,300,400]
areas = []
times_ = []

for n in n_points:
    st_time = time.time()
    fs = fermi_surface(cif_file,PdCoO2_dispersion,0,density_points=n)
    areas += [Fermi_surface_area(fs)]
    times_ += [-(st_time-time.time())]
    print("Total calculation time : \n density of points : ", n, "\n time : ", -st_time+time.time())

fig,ax = plt.subplots(2,1)

ax[0].plot(n_points,areas,ls='-',marker='D')
ax[1].plot(n_points,times_,ls='-',marker='D')

# ax[0].set_xlabel("Points per dimension in fractional grid")
ax[0].set_ylabel("Calculated area")
ax[1].set_ylabel("Execution time (s)")
ax[0].set_xlabel("Points per dimension in fractional grid (total nº of points is n^3)")
plt.show()
