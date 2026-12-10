import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from translation_back_FBZ import translation_to_1stBZ
def plot_cube_faces(self,ax):

    """
    This function plots a cube in axis ax. Used to plot the BZ in fractional space
    """
    # Define the vertices of the cube
    vertices = np.array([[-0.5, -0.5, -0.5],
                         [0.5, -0.5, -0.5],
                         [0.5, 0.5, -0.5],
                         [-0.5, 0.5, -0.5],
                         [-0.5, -0.5, 0.5],
                         [0.5, -0.5, 0.5],
                         [0.5, 0.5, 0.5],
                         [-0.5, 0.5, 0.5]])
    # Define the faces of the cube
    faces = [[vertices[j] for j in [0, 1, 2, 3]],
             [vertices[j] for j in [4, 5, 6, 7]],
             [vertices[j] for j in [0, 1, 5, 4]],
             [vertices[j] for j in [2, 3, 7, 6]],
             [vertices[j] for j in [1, 2, 6, 5]],
             [vertices[j] for j in [4, 7, 3, 0]]]
    # Plot the faces
    poly3d = Poly3DCollection(faces, facecolors='cyan', linewidths=1, edgecolors='r', alpha=.25)
    ax.add_collection3d(poly3d)
    ax.set_xlabel('kx')
    ax.set_ylabel('ky')
    ax.set_zlabel('kz')

def print_BZ(self,ax, BZ,color = "k", alpha = 0.3):
    """
    Prints the Brillouin Zone in the axis ax.
    BZ must be a SpacegroupAnalizer.get_primitive_standard_structure.lattice.get_brillouin_zone() object
    """
    BZ = BZ.lattice.get_brillouin_zone()
    for face in BZ:
        # face = rotate_points(face,90,axis ='z')
        vertices = np.array(face)
        # print(face)
        poly3d = Poly3DCollection([vertices])
        poly3d.set_alpha(alpha)
        poly3d.set_edgecolor(color)
        poly3d.set_facecolor(color)
        # ax.scatter(face[0],face[1],face[2],c="r")
        ax.add_collection3d(poly3d)



def fig3D(self):
    """
    Show Discretized 3D Fermi Surface.
    """

    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    
    mesh = Poly3DCollection(self.kf[self.faces])
    mesh.set_edgecolor('r')
    ax.add_collection3d(mesh)
    
    self.print_BZ(ax,self.prim,alpha = 0.1)
    
    ax.set_xlim(-1.25,1.25)
    ax.set_ylim(-1.25,1.25)
    ax.set_zlim(-1.25,1.25)

    plt.show()  


def fig3D_translated(self):
    """
    Show Discretized 3D Fermi Surface.
    """

    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    kf_translated = translation_to_1stBZ(self.kf)

    ax.scatter(kf_translated[0,:], kf_translated[1,:], kf_translated[2,:], color='b', marker='.',s = 0.5 ,alpha = 0.3,label = 'transport package')
    self.print_BZ(ax,self.prim)
    
    ax.set_xlim(-1.25,1.25)
    ax.set_ylim(-1.25,1.25)
    ax.set_zlim(-1.25,1.25)

    plt.show()
       

def fig3D_fractional_space(self):
    """
    Show discretized 3D Fermi surface in fractional space
    """

    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    rot_mat = self.prim.lattice.matrix
    kf_rot = np.matmul()

    ax.scatter(kf_rot[0,:], kf_rot[1,:], kf_rot[2,:], color='b', marker='.',s = 0.5 ,alpha = 0.3,label = 'transport package')
    self.print_BZ(ax,self.prim)
    
    ax.set_xlim(-0.8,0.8)
    ax.set_ylim(-0.8,0.8)
    ax.set_zlim(-0.8,0.8)

    plt.show()

def fig3D_velocities(self,mask = False):
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    if mask:
        mask = [(1>= self.kf[0,i] >= 0) and (1>= self.kf[1,i] >= 0) and (1>= self.kf[2,i] >= 0) for i in range(self.kf.shape[1])]
        kf_vis = self.kf[:,mask]
        vf_vis = self.vf[:,mask]


    ax.scatter(kf_vis[0,:], kf_vis[1,:], kf_vis[2,:], color='b', marker='.',s = 0.5 ,alpha = 0.2,label = 'transport package')
    ax.quiver(kf_vis[0,:], kf_vis[1,:], kf_vis[2,:], vf_vis[0,:], vf_vis[1,:], vf_vis[2,:], color = 'k',length=0.1, normalize=True)


    