import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes
from scipy.spatial import Delaunay

# Parse the CIF file
cif_file = "cif_files/CoPdO2.cif"
structure = Structure.from_file(cif_file)
print(structure)

# Analyze the structure to get the symmetry information
analyzer = SpacegroupAnalyzer(structure)
primitive_structure = analyzer.get_primitive_standard_structure()
# print(primitive_structure)

lattice = primitive_structure.lattice


# Compute the Wigner-Seitz cell
brillouin_zone = lattice.get_brillouin_zone()

# Visualize the Wigner-Seitz cell
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

# Add the Brillouin to the plot
for face in brillouin_zone:
    vertices = np.array(face)
    poly3d = Poly3DCollection([vertices])
    poly3d.set_alpha(0.5)
    poly3d.set_edgecolor('k')
    ax.add_collection3d(poly3d)

# Compute the bounding box of the Wigner-Seitz cell
all_vertices = np.concatenate(brillouin_zone)
min_coords = all_vertices.min(axis=0)
max_coords = all_vertices.max(axis=0)
center_coords = (min_coords + max_coords) / 2

# # Generate a 3D grid of points within the bounding box
num_points = 30  # Number of points per dimension
x = np.linspace(min_coords[0], max_coords[0], num_points)
y = np.linspace(min_coords[1], max_coords[1], num_points)
z = np.linspace(min_coords[2], max_coords[2], num_points)
xx, yy, zz = np.meshgrid(x, y, z)
grid_points = np.vstack([xx.ravel(), yy.ravel(), zz.ravel()]).T

# Create a Delaunay triangulation of the Wigner-Seitz cell vertices
delaunay = Delaunay(all_vertices)

# Check if each grid point is inside the Wigner-Seitz cell
inside_mask = delaunay.find_simplex(grid_points) >= 0
inside_points = grid_points[inside_mask]

# Create a 3D mask for points inside the Wigner-Seitz cell
distance_field = np.zeros((num_points, num_points, num_points))
for i, point in enumerate(grid_points):
    xi, yi, zi = np.unravel_index(i, (num_points, num_points, num_points))
    distance_field[xi, yi, zi] = np.linalg.norm(point - center_coords)

# Define the radius for the sphere
sphere_radius = 1# * min((max_coords - min_coords) / 2)

# Apply the Marching Cubes algorithm to extract the sphere surface
verts, faces, _, _ = marching_cubes(distance_field, level=sphere_radius, spacing=(x[1] - x[0], y[1] - y[0], z[1] - z[0]), mask = inside_mask.reshape((num_points,num_points,num_points)))

# # Adjust the vertices to recenter the sphere within the Wigner-Seitz cell
verts += min_coords

# # Clip the sphere with the Wigner-Seitz cell
# clipped_verts = []
# clipped_faces = []
# vert_index_map = {}
# for i, vert in enumerate(verts):
#     if delaunay.find_simplex(vert) >= 0:
#         vert_index_map[i] = len(clipped_verts)
#         clipped_verts.append(vert)

# clipped_verts = np.array(clipped_verts)

# for face in faces:
#     if all(delaunay.find_simplex(verts[vert_idx]) >= 0 for vert_idx in face):
#         new_face = [vert_index_map[vert_idx] for vert_idx in face]
#         clipped_faces.append(new_face)

# clipped_faces = np.array(clipped_faces)

# Plot the clipped sphere
mesh = Poly3DCollection(verts[faces])
mesh.set_edgecolor('k')
ax.add_collection3d(mesh)

# Set plot limits and labels
ax.set_xlim(min_coords[0], max_coords[0])
ax.set_ylim(min_coords[1], max_coords[1])
ax.set_zlim(min_coords[2], max_coords[2])

ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')

ax.view_init(elev=20., azim=30)  # Set the view angle for better visualization

plt.show()
