import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from scipy.interpolate import RegularGridInterpolator
from skimage.measure import marching_cubes
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from math import cos

n = 21

# Define the hexagonal lattice of the material (e.g., graphene)
lattice = Lattice.hexagonal(2.46, 6.7)  # Example values for a hexagonal lattice
structure = Structure(lattice, ["C"], [[0, 0, 0]])  # Example structure
analyzer = SpacegroupAnalyzer(structure)
primitive_structure = analyzer.get_primitive_standard_structure()
reciprocal_lattice = primitive_structure.lattice.reciprocal_lattice
ir_mesh = analyzer.get_ir_reciprocal_mesh(mesh=(n, n, n))
ir_mesh = np.array([a[0] for a in ir_mesh])
# analyzer.get_conventional_to_primitive_transformation_matrix(ir_mesh)
ir_mesh_cart = reciprocal_lattice.get_cartesian_coords(ir_mesh)

# # Full reducible lattice
# ir_mesh = analyzer.get_ir_reciprocal_mesh_map(mesh=(10, 10, 10))[0]
# ir_mesh_cart = reciprocal_lattice.get_cartesian_coords(ir_mesh)


# lattice.get_miller_index_from_coords()
# kxx, kyy, kzz = np.meshgrid(ir_mesh_cart[:, 0], ir_mesh_cart[:, 1], ir_mesh_cart[:, 2], indexing='ij')
# grid_points = np.vstack([kxx.ravel(), kyy.ravel(), kzz.ravel()]).T

# # Compute energies at each point in the grid
# # Given constants
# t = 1
# tp = -0.136
# tpp = 0.068
# tz = 0.07
# fermi_level = 0.83

# # Energy function
# def energies_function(kx, ky, kz):
#     a, b, c = 1, 1, 1  # Assuming unit lattice vectors for simplicity
#     epsilon = -2*t*(cos(a*kx) + cos(b*ky)) + \
#               -4*tp*cos(a*kx)*cos(b*ky) + \
#               -2*tpp*(cos(2*a*kx) + cos(2*b*ky)) + \
#               -2*tz*(cos(a*kx) - cos(b*ky))**2*cos(a*kx/2)*cos(b*ky/2)*cos(c*kz/2)
#     return epsilon

# energies = np.array([energies_function(k[0], k[1], k[2]) for k in cartesian_kgrid])
# energies = energies_function(kxx, kyy, kzz)

# # Create interpolator for energies in fractional coordinates
# interpolator = RegularGridInterpolator((frac_kx, frac_ky, frac_kz), energies.reshape(n, n, n), method='linear', bounds_error=False, fill_value=None)

# # Interpolate energies onto the structured grid
# structured_energies = interpolator(frac_kgrid)

# # Apply marching cubes to extract the isosurface at the Fermi level
# vertices, faces, normals, values = marching_cubes(energies, level=fermi_level)

# # Transform vertices back to the Cartesian coordinates
# fermi_surface_points = reciprocal_lattice.get_cartesian_coords(vertices / (n - 1) - 0.5)


# Compute the Wigner-Seitz cell (First Brillouin Zone)
wigner_seitz_cell = lattice.get_brillouin_zone() # unit cell in real space
# wigner_seitz_cell = reciprocal_lattice.get_wigner_seitz_cell() # unit cell in reciprocical space

# Plot the Cartesian grid and the FBZ on the same plot
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')


# Plot the Cartesian grid
ax.scatter(ir_mesh_cart[:, 0], ir_mesh_cart[:, 1], ir_mesh_cart[:, 2], c='red', marker='o', s=10, label='Cartesian Grid')

# Plot the Wigner-Seitz cell (First Brillouin Zone)
for face in wigner_seitz_cell:
    vertices = np.array(face)
    poly3d = Poly3DCollection([vertices], alpha=0.3, edgecolor='k', facecolor='gray')
    ax.add_collection3d(poly3d)

ax.set_title('Cartesian Grid and First Brillouin Zone')
ax.set_xlabel('kx')
ax.set_ylabel('ky')
ax.set_zlabel('kz')

# Set the limits to ensure proper visualization
ax.set_xlim([-np.pi, np.pi])
ax.set_ylim([-np.pi, np.pi])
ax.set_zlim([-np.pi, np.pi])

plt.legend()
plt.show()
