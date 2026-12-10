import numpy as np
import trimesh
from scipy.spatial import Delaunay, ConvexHull
import pickle

with open("fs", 'rb') as file:
    points = pickle.load(file)

# # Define your points (example with random points on a sphere)
# num_points = 100
# points = np.random.randn(num_points, 3)
# points /= np.linalg.norm(points, axis=1)[:, np.newaxis]  # Normalize to make them lie on a sphere

# Perform Delaunay triangulation
tri = Delaunay(points[:, :2])  # Project points to 2D for triangulation
# tri = ConvexHull(points)

# Create the mesh
mesh = trimesh.Trimesh(vertices=points, faces=tri.simplices)

# Visualize the mesh
mesh.show()

# Save the mesh to a file
# mesh.export('surface_mesh.obj')



# def generate_trimesh_mesh(points):