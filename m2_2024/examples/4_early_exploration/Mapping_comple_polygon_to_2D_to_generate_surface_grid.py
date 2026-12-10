import numpy as np
from scipy.spatial import Delaunay
from scipy.linalg import svd
from shapely.geometry import Polygon, Point
from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import matplotlib.pyplot as plt
from scipy.interpolate import griddata


def generate_equidistant_points(point1, point2, density):
    p1 = np.array(point1)
    p2 = np.array(point2)
    t_values = np.linspace(0, 1, density + 2)  # +2 to include the endpoints
    points = [p1 + t * (p2 - p1) for t in t_values]
    return points

def generate_point_cloud(ax,BZ,density = 5, Visualize = False):
    # vertices_BZ = np.concatenate(BZ)
    vertices_BZ = BZ
    cloud = []
    for i, v_i in enumerate(vertices_BZ):
        for j , v_j in enumerate(vertices_BZ):
            if not(i == j):
                cloud += [generate_equidistant_points(v_i,v_j,density)]
    cloud = np.concatenate(np.array(cloud))

    if Visualize:
        ax.scatter(cloud[:,0],cloud[:,1],cloud[:,2], c='r', marker='o', s = 1)


    return cloud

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

def distance(point1, point2):
    return np.linalg.norm(point1 - point2)

def sort_by_nearest_neighbor(points):
    points = np.array(points)
    sorted_points = [points[0]]
    remaining_points = list(points[1:])

    while remaining_points:
        last_point = sorted_points[-1]
        distances = np.array([distance(last_point, point) for point in remaining_points])
        nearest_index = np.argmin(distances)
        sorted_points.append(remaining_points.pop(nearest_index))

    return np.array(sorted_points)

def surface_grid(ax,vertices,resolution,Visualize = False):
    vertices = sort_by_nearest_neighbor(vertices)
    vertex_grid = []
    n_vertices = len(vertices)
    print("Vertices to investigate : ", vertices, "\n Number of vetices : ",  n_vertices)
    if n_vertices % 2 != 0:
        print("Number of vertices is odd, vertex_grid not possible for now")
        return
    
    n_parallel_sides = n_vertices//2
    for i in range(n_vertices):
        print(i)
        # print("Points to interpolate : ",vertices[i]," and ",vertices[i+1])
        if not(i == n_vertices-1):
            # print("Points to interpolate : ",vertices[i]," and ",vertices[i+1])
            vertex_grid += [generate_equidistant_points(vertices[i],vertices[i+1],density = resolution)]
        else: 
            # print("Points to interpolate : ",vertices[i]," and ",vertices[0])
            vertex_grid += [generate_equidistant_points(vertices[i],vertices[0],density = resolution)]

    surface_grid = []

    for k in range(n_parallel_sides):
        for _ in range(resolution):
            surface_grid += [generate_equidistant_points(vertex_grid[k][_],vertex_grid[k+n_parallel_sides][-_-1],resolution)]
    

    vertex_grid = np.concatenate(np.array(vertex_grid))
    surface_grid = np.concatenate(np.array(surface_grid))
    total_grid = np.concatenate((vertex_grid,surface_grid),axis = 0)

    if Visualize:
        ax.scatter(total_grid[:,0],total_grid[:,1],total_grid[:,2], c='r', marker='o', s = 1)

    return total_grid

def countour_lines(grid,e,ax):


    
    x = grid[:,0]
    y = grid[:,1]
    z = grid[:,2] 

    xi = np.linspace(-1.5, 1.5, len(grid[:,0]))
    yi = np.linspace(-1.5, 1.5, len(grid[:,0]))

    scalar_map = e(x,y,z)

    X, Y = np.meshgrid(xi, yi)
    
    # Interpolate z values on the grid
    Z = griddata((xi, yi), scalar_map , (X, Y), method='cubic')


    # Surface plot
    ax.plot_trisurf(x, y, z, cmap='viridis', alpha=0.6)
    
    # Contour lines on the surface
    ax.contour(X, Y, Z, levels=np.linspace(Z.min(), Z.max(), 10), cmap='rainbow', offset=min(z))
    
    plt.title('3D Surface with Contour Lines')
    plt.xlabel('X axis')
    plt.ylabel('Y axis')
    ax.set_zlabel('Z axis')
    plt.show()


cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)

# Analyze the structure to find the space group
analyzer = SpacegroupAnalyzer(structure)
prim = analyzer.get_primitive_standard_structure()
BZ_vertices = prim.lattice.get_brillouin_zone()
RL_basis = prim.lattice.reciprocal_lattice.matrix

def trial_dispersion(x,y,z):
    return x**2+y**2+z**2

fig = plt.figure()
ax = fig.add_subplot(111,projection='3d') 

# claude_approach(ax,BZ_vertices[0],density = 5,Visualize=True)
# ChatGPT_approach(ax,BZ_vertices[0],density = 10,Visualize=True)

grid = surface_grid(ax,BZ_vertices[1],30,Visualize=False)
countour_lines(grid,trial_dispersion,ax)
print_BZ(ax,[BZ_vertices[1]])
ax.view_init(elev=43, azim=30)
ax.set_xlim([-2,2])
ax.set_ylim([-2,2])
ax.set_zlim([-2,2])
plt.show()