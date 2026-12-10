import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from scipy.interpolate import RegularGridInterpolator
from skimage.measure import marching_cubes
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from math import cos

# Given constants
t = 1
tp = -0.136
tpp = 0.068
tz = 0.07
fermi_level = 0

# Energy function
def energies_function(kx, ky, kz):
    a, b, c = 1, 1, 1  # Assuming unit lattice vectors for simplicity
    epsilon = -2*t*(cos(a*kx) + cos(b*ky)) + \
              -4*tp*cos(a*kx)*cos(b*ky) + \
              -2*tpp*(cos(2*a*kx) + cos(2*b*ky)) + \
              -2*tz*(cos(a*kx) - cos(b*ky))**2*cos(a*kx/2)*cos(b*ky/2)*cos(c*kz/2)
    return epsilon

# Define the reciprocal lattice of the material (e.g., copper)
# lattice = Lattice.cubic(3.6)  # Use a realistic lattice constant for copper
# structure = Structure(lattice, ["Cu"], [[0, 0, 0]])

# Parse the CIF file
cif_file = "CoPdO2.cif"
structure = Structure.from_file(cif_file)
analyzer = SpacegroupAnalyzer(structure)
primitive_structure = analyzer.get_primitive_standard_structure()
lattice = primitive_structure.lattice
print(lattice)
reciprocal_lattice = primitive_structure.lattice.reciprocal_lattice
# Compute the Wigner-Seitz cell (First Brillouin Zone)
wigner_seitz_cell = reciprocal_lattice.get_wigner_seitz_cell()


# Generate a structured grid in the fractional coordinates
n = 20  # Number of divisions along each axis
frac_kx = np.linspace(-0.5, 0.5, n)
frac_ky = np.linspace(-0.5, 0.5, n)
frac_kz = np.linspace(-0.5, 0.5, n)
frac_kgrid = np.array(np.meshgrid(frac_kx, frac_ky, frac_kz)).T.reshape(-1, 3)

# Compute energies at each point in the grid
cartesian_kgrid = reciprocal_lattice.get_cartesian_coords(frac_kgrid)
energies = np.array([energies_function(k[0], k[1], k[2]) for k in cartesian_kgrid])

# Create interpolator for energies in fractional coordinates
interpolator = RegularGridInterpolator((frac_kx, frac_ky, frac_kz), energies.reshape(n, n, n), method='linear', bounds_error=False, fill_value=None)

# Interpolate energies onto the structured grid
structured_energies = interpolator(frac_kgrid)

# Apply marching cubes to extract the isosurface at the Fermi level
vertices, faces, normals, values = marching_cubes(structured_energies.reshape(n, n, n), level=fermi_level)

# Transform vertices back to the Cartesian coordinates
fermi_surface_points = reciprocal_lattice.get_cartesian_coords(vertices / (n - 1))

# Plot the fractional grid
fig1 = plt.figure()
ax1 = fig1.add_subplot(111, projection='3d')
ax1.scatter(frac_kgrid[:, 0], frac_kgrid[:, 1], frac_kgrid[:, 2], c='blue', marker='o', s=10)
ax1.set_title('Fractional Grid')
ax1.set_xlabel('kx')
ax1.set_ylabel('ky')
ax1.set_zlabel('kz')
ax1.set_xlim([-0.5, 0.5])
ax1.set_ylim([-0.5, 0.5])
ax1.set_zlim([-0.5, 0.5])

# Plot the Cartesian grid
fig2 = plt.figure()
ax2 = fig2.add_subplot(111, projection='3d')
ax2.scatter(cartesian_kgrid[:, 0], cartesian_kgrid[:, 1], cartesian_kgrid[:, 2], c='red', marker='o', s=10)
ax2.set_title('Cartesian Grid')
ax2.set_xlabel('kx')
ax2.set_ylabel('ky')
ax2.set_zlabel('kz')
ax2.set_xlim([-np.pi, np.pi])
ax2.set_ylim([-np.pi, np.pi])
ax2.set_zlim([-np.pi, np.pi])


# Plot the Wigner-Seitz cell (First Brillouin Zone)
for face in wigner_seitz_cell:
    vertices = np.array(face)
    poly3d = Poly3DCollection([vertices], alpha=0.3, edgecolor='k', facecolor='gray')
    ax2.add_collection3d(poly3d)


# # Plot the Fermi surface and the FBZ
# fig3 = plt.figure()
# ax3 = fig3.add_subplot(111, projection='3d')

# # Plot the Fermi surface
# mesh = Poly3DCollection(fermi_surface_points[faces], alpha=0.7, facecolor='cyan')
# ax3.add_collection3d(mesh)

# # Plot the Wigner-Seitz cell (First Brillouin Zone)
# for face in wigner_seitz_cell:
#     vertices = np.array(face)
#     poly3d = Poly3DCollection([vertices], alpha=0.3, edgecolor='k', facecolor='gray')
#     ax3.add_collection3d(poly3d)

# ax3.set_title('Fermi Surface and Brillouin Zone')
# ax3.set_xlabel('kx')
# ax3.set_ylabel('ky')
# ax3.set_zlabel('kz')

# # Set the limits to ensure proper visualization
# ax3.set_xlim([-np.pi, np.pi])
# ax3.set_ylim([-np.pi, np.pi])
# ax3.set_zlim([-np.pi, np.pi])

plt.show()
