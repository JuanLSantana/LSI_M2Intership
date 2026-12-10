from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
from scipy.spatial import Delaunay

# Parse the CIF file
cif_file = "Code/CoPdO2.cif"
structure = Structure.from_file(cif_file)

# Analyze the structure to get the symmetry information
analyzer = SpacegroupAnalyzer(structure)
primitive_structure = analyzer.get_primitive_standard_structure()

lattice = primitive_structure.lattice
reciprocal_lattice = primitive_structure.lattice.reciprocal_lattice

# Compute the Wigner-Seitz cell
wigner_seitz_cell = lattice.get_brillouin_zone()

# Visualize the Wigner-Seitz cell
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

# Add the Wigner-Seitz cell to the plot
for face in wigner_seitz_cell:
    vertices = np.array(face)
    poly3d = Poly3DCollection([vertices])
    poly3d.set_alpha(0.5)
    poly3d.set_edgecolor('k')
    ax.add_collection3d(poly3d)

# Compute the bounding box of the Wigner-Seitz cell
all_vertices = np.concatenate(wigner_seitz_cell)
min_coords = all_vertices.min(axis=0)
max_coords = all_vertices.max(axis=0)

# Generate a 3D grid of points within the bounding box
num_points = 20  # Number of points per dimension
x = np.linspace(min_coords[0], max_coords[0], num_points)
y = np.linspace(min_coords[1], max_coords[1], num_points)
z = np.linspace(min_coords[2], max_coords[2], num_points)
xx, yy, zz = np.meshgrid(x, y, z)
grid_points = np.vstack([xx.ravel(), yy.ravel(), zz.ravel()]).T

# Create a Delaunay triangulation of the Wigner-Seitz cell
delaunay = Delaunay(all_vertices)

# Check if each grid point is inside the Wigner-Seitz cell
inside_points = grid_points[delaunay.find_simplex(grid_points) >= 0]

# Plot the grid points inside the Wigner-Seitz cell
ax.scatter(inside_points[:, 0], inside_points[:, 1], inside_points[:, 2], s=1, color='red')

# Set plot limits and labels
ax.set_xlim(min_coords[0], max_coords[0])
ax.set_ylim(min_coords[1], max_coords[1])
ax.set_zlim(min_coords[2], max_coords[2])

ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')

ax.view_init(elev=20., azim=30)  # Set the view angle for better visualization

plt.show()


