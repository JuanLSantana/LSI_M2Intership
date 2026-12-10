import numpy as np
from scipy.interpolate import griddata
import matplotlib.pyplot as plt

# Example scattered data points
x = np.random.rand(100)
y = np.random.rand(100)
z = np.sin(x * np.pi) * np.cos(y * np.pi)

# Create a grid for interpolation
xi = np.linspace(0, 1, 100)
yi = np.linspace(0, 1, 100)
X, Y = np.meshgrid(xi, yi)

# Interpolate z values on the grid
Z = griddata((x, y), z, (X, Y), method='cubic')

# Plot the interpolated data
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')

# Surface plot
ax.plot_trisurf(x, y, z, cmap='viridis', alpha=0.6)

# Contour lines on the surface
ax.contour(X, Y, Z, levels=np.linspace(Z.min(), Z.max(), 10), cmap='rainbow', offset=min(z))

plt.title('3D Surface with Contour Lines')
plt.xlabel('X axis')
plt.ylabel('Y axis')
ax.set_zlabel('Z axis')
plt.show()
