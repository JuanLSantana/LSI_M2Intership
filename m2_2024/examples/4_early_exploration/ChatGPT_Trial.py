import numpy as np
import vtk
from scipy.spatial import Delaunay
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

def create_3d_surface(points):
    # Create a PolyData object
    polydata = vtk.vtkPolyData()
    points_vtk = vtk.vtkPoints()
    for point in points:
        points_vtk.InsertNextPoint(point)
    
    # Create a cell array to store the triangles
    triangles = vtk.vtkCellArray()
    delaunay = Delaunay(points[:, :2])
    for simplex in delaunay.simplices:
        triangle = vtk.vtkTriangle()
        for i in range(3):
            triangle.GetPointIds().SetId(i, simplex[i])
        triangles.InsertNextCell(triangle)
    
    # Assign points and triangles to the PolyData object
    polydata.SetPoints(points_vtk)
    polydata.SetPolys(triangles)
    
    return polydata

def generate_points_on_surface(polydata, density):
    # Generate points on the surface
    bounds = polydata.GetBounds()
    num_points = int(density * (bounds[1] - bounds[0]) * (bounds[3] - bounds[2]) * (bounds[5] - bounds[4]))
    points = np.random.rand(num_points, 3)
    points[:, 0] = points[:, 0] * (bounds[1] - bounds[0]) + bounds[0]
    points[:, 1] = points[:, 1] * (bounds[3] - bounds[2]) + bounds[2]
    points[:, 2] = points[:, 2] * (bounds[5] - bounds[4]) + bounds[4]
    
    return points

def plot_3d_surface(polydata, filled_points):
    # Extract points and triangles from the polydata
    points = np.array([polydata.GetPoint(i) for i in range(polydata.GetNumberOfPoints())])
    triangles = []
    polydata.GetPolys().InitTraversal()
    idList = vtk.vtkIdList()
    while polydata.GetPolys().GetNextCell(idList):
        triangles.append([idList.GetId(j) for j in range(idList.GetNumberOfIds())])
    
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')
    
    # Plot the surface
    ax.add_collection3d(Poly3DCollection(points[triangles], facecolors='cyan', linewidths=1, edgecolors='r', alpha=.25))
    
    # Plot the filled points
    ax.scatter(filled_points[:, 0], filled_points[:, 1], filled_points[:, 2], c='b', marker='o')
    
    # Set plot limits
    ax.set_xlim(points[:, 0].min(), points[:, 0].max())
    ax.set_ylim(points[:, 1].min(), points[:, 1].max())
    ax.set_zlim(points[:, 2].min(), points[:, 2].max())
    
    plt.show()

# Example usage
points = np.array([
    [0, 0, 0],
    [1, 0, 0],
    [1, 1, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 0, 1],
    [1, 1, 1],
    [0, 1, 1]
])

surface = create_3d_surface(points)
density = 0.1
filled_points = generate_points_on_surface(surface, density)
plot_3d_surface(surface, filled_points)
