import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay
import time

def generate_equidistant_points(point1, point2, density):
    """
    Generate equidistant points between two points in 3D space.
    
    Parameters:
    - point1: A tuple or list of coordinates (x1, y1, z1)
    - point2: A tuple or list of coordinates (x2, y2, z2)
    - density: Number of points to generate between point1 and point2
    
    Returns:
    - points: A list of equidistant points in 3D space
    """
    # Convert points to numpy arrays for easier manipulation
    p1 = np.array(point1)
    p2 = np.array(point2)
    
    # Generate linearly spaced numbers between 0 and 1
    t_values = np.linspace(0, 1, density + 2)  # +2 to include the endpoints
    
    # Interpolate points
    points = [p1 + t * (p2 - p1) for t in t_values]
    
    return points

cif_file = "cif_files/CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)

sga = SpacegroupAnalyzer(structure)
conv = sga.get_conventional_standard_structure()
prim = sga.get_primitive_standard_structure()

primBZ = prim.lattice.get_brillouin_zone()

def generate_surface_point_cloud(BZ,n_points = 5):
    vertices_BZ = np.concatenate(BZ)
    n_pairs_of_vertices = len(vertices_BZ)*(len(vertices_BZ)-1)
    # cloud = np.ndarray((n_points,n_pairs_of_vertices))
    cloud = []
    for i, v_i in enumerate(vertices_BZ):
        for j , v_j in enumerate(vertices_BZ):
            if not(i == j):
                # cloud[:,i*len(vertices_BZ)+j] = generate_equidistant_points(v_i,v_j,n_points)
                cloud += [generate_equidistant_points(v_i,v_j,n_points)]
    return np.concatenate(cloud)


start_time = time.time()
surf_cloud = generate_surface_point_cloud(primBZ)
print(surf_cloud)
print(np.shape(surf_cloud))
print("Time taken : ", time.time()-start_time)
print("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~444")



#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# # Separate the points into x, y, z coordinates for plotting
x, y, z = zip(*surf_cloud) 

# Plot the points in 3D
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

# Plot the points
ax.scatter(x,y,z,c='k',edgecolors = "r",marker = 'o',s = 1)

# # Plot the line connecting the points
# ax.plot(x,y,z,lw = 1)

# Set labels
ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')
ax.set_title('Equidistant Points Between Two 3D Points')

# Show legend
ax.legend()

# Show plot
plt.show()