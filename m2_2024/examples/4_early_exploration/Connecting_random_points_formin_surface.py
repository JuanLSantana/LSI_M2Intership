import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from scipy.spatial import KDTree

# Step 1: Generate random 3D points
num_points = 50
points = np.random.rand(num_points, 3)

# Step 2: Find the 4 nearest neighbors for each point
tree = KDTree(points)
nearest_neighbors = tree.query(points, k=5)[1]

# Step 3: Generate polygons by connecting each point to its 4 nearest neighbors
# (excluding the point itself which is the first neighbor)
edges = set()
for i in range(num_points):
    for j in nearest_neighbors[i][1:]:  # Skip the first one since it's the point itself
        edge = tuple(sorted([i, j]))  # Sort to avoid duplicate edges
        edges.add(edge)

# Step 4: Plotting the points and edges in 3D
fig = plt.figure(figsize=(10, 10))
ax = fig.add_subplot(111, projection='3d')
ax.scatter(points[:, 0], points[:, 1], points[:, 2], color='blue')

for edge in edges:
    p1, p2 = points[edge[0]], points[edge[1]]
    ax.plot([p1[0], p2[0]], [p1[1], p2[1]], [p1[2], p2[2]], color='red')

ax.set_title('Polygons formed by connecting each point to its 4 nearest neighbors in 3D')
plt.show()
