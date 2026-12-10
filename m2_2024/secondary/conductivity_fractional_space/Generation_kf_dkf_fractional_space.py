import numpy as np
from scipy.constants import pi
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from skimage.measure import marching_cubes


def plot_cube_faces(ax):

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

def print_BZ(ax, BZ,color = "k", alpha = 0.3):
    """
    Prints the Brillouin Zone in the axis ax.
    BZ must be a SpacegroupAnalizer.get_primitive_standard_structure.lattice.get_brillouin_zone() object
    
    """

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

    ax.set_xlabel('kx')
    ax.set_ylabel('ky')
    ax.set_zlabel('kz')

def marching_cubes_fractional_space(cif_file,e,epsilon,density_points = 30,Visualize_fracspace=False,translate=True):
    """
    Marching cubes algorithm

    Inputs :
    cif_file -> a string containing the location of the cif file to construct the Brillouin Zone
    e -> The dispersion we are interested in
    epsilon -> energy level for marching cubes
    density of points -> The number of points per dimension of the grid in fractional space. Could be res_xy or res_z in the future
    Visualize -> Visualization of the points conforming the surface in reciprocal space
    Visualize_fracspace -> Visualization of the isoenergy points in fractional space


    Output : 
    verts -> The points calculated by marching cubes to belong to the FS in reciprocal space    
    """
    ###~~~~~~~~~~~~~~~~~~~In principle the only thing we should modify is this block between ~ symbols ~~~~~~~~~~~~~~~~~~~~~4
    structure = Structure.from_file(cif_file)

    sga = SpacegroupAnalyzer(structure)
    prim = sga.get_primitive_standard_structure()
    
    reciprocal_lattice = prim.lattice.reciprocal_lattice
    prim_basis = reciprocal_lattice.matrix

    # Fractional space grid
    n = density_points
    frac_kx = np.linspace(-0.5, 0.5, n)
    frac_ky = np.linspace(-0.5, 0.5, n)
    frac_kz = np.linspace(-0.5, 0.5, n)
    frac_kgrid = np.array(np.meshgrid(frac_kx, frac_ky, frac_kz))
    

    #!!!!!!!!!!! Important step here, which I don't understand. We must rotate the axis of the reciprocal basis by 90 degrees here if we want to achieve the correct surface. This is true for every dispersion. Maybe the Brillouin Zone is not well defined by pymatgen, or the reciprocal lattice vector are exchanged, or the transformation is not straightforward somehow. Still don't understand !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    def R(theta):
        theta = np.radians(theta)
        return [[np.cos(theta),-np.sin(theta),0],[np.sin(theta),np.cos(theta),0],[0,0,1]]
    
    cart_kgrid = np.matmul(np.matmul(prim_basis,R(90)).T,frac_kgrid.reshape(3,-1)).reshape(3,n,n,n) # Traslation to reciprocal space plus reshape to the form of a meshgrid again
    #!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    eps = e(*cart_kgrid) # Evaluation in reciprocal space
    
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~4

    # Marching cubes in fractional space
    verts, faces, _, _ = marching_cubes(eps,
            level=epsilon, spacing=(frac_kx[1]-frac_kx[0],
                                    frac_ky[1]-frac_ky[0],
                                    frac_kz[1]-frac_kz[0]),
                                    method='lewiner')
    
    # Recenter the Fermi surface after Marching Cube in the center of the fractional space BZ
    verts[:,0] = verts[:,0] - frac_kx[-1]
    verts[:,1] = verts[:,1] - frac_ky[-1]
    verts[:,2] = verts[:,2] - frac_kz[-1]

    if translate:
        verts = np.matmul(verts,prim_basis)

    if Visualize_fracspace:  

        #Visualization of points and BZ in fractional space
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')


        mesh = Poly3DCollection(verts[faces])
        mesh.set_edgecolor('k')
        ax.add_collection3d(mesh)
        ax.scatter(verts[:,0],verts[:,1],verts[:,2],c = "b",alpha = 0.2,s=0.5)
        
        if translate:
            print_BZ(ax,prim.lattice.get_brillouin_zone())
            ax.set_xlim([-1.75,1.75])
            ax.set_ylim([-1.75,1.75])
            ax.set_zlim([-1.75,1.75])
        else:
            plot_cube_faces(ax)
            ax.set_xlim([-0.75,0.75])
            ax.set_ylim([-0.75,0.75])
            ax.set_zlim([-0.75,0.75])
        ax.view_init(elev=43, azim=30)


        plt.show()
    triangles = verts[faces]
    # Calculate areas
    sides = np.diff(triangles, axis=-2)
    # vectors that represent the sides of the triangles
    normal_vecs = np.cross(sides[...,0,:], sides[...,1,:])
    # cross product of two vectors
    # of the faces to calculate the areas of the triangles
    areas = np.linalg.norm(normal_vecs, axis=-1)/2
    # calculate the area of the triangles
    # by taking the norm of the cross product vector and divide by 2

    # Compute weight of each kf in surface integral
    dkf = np.zeros(len(verts))
    verts_repeated = faces.flatten() # shape is (3*N_faces)
    weights = np.repeat(areas/3, 3)  #1/3 for the volume of an irregular triangular prism
    dkf += np.bincount(verts_repeated, weights)
    kf = verts.transpose()
    # kf = np.matmul(kf.T,prim_basis).T

    return kf, dkf

def free_e(kx,ky,kz):
    mu = 0
    t = 1000
    return mu + t*(kx**2+ky**2)

def PdCoO2_dispersion(kx,ky,kz):
    """
    Simple dispersion from ARPES
    """
    energy_scale = -789
    
    t = energy_scale  #'t' : 1.0 ,
    mu = 0.75*np.abs(t)#"mu":-0.35,
    tp = 0.192/(energy_scale*1e-3)*t   #'tp' : -0.044344122151911115 ,
    tpp = 0.4/(energy_scale*1e-3)*t  #'tpp' : -0.1325595408156171 ,
    tppp =  0#0.0020714352142975996 ,
    tz = 0.001*t
    a = 2.86
    b = 2.86
    c = 17.87
    return mu + t*(2*np.cos(np.sqrt(3)/2*a*kx)*np.cos(1/2*b*ky) + np.cos(b*ky)) + tp*(2*np.cos(np.sqrt(3)/2*a*kx)*np.cos(3/2*b*ky) + np.cos(np.sqrt(3)*a*kx)) + tpp + tz

def NCCO_dispersion(kx,ky,kz):
    a =  3.94
    b =  3.94
    c =  12.05

    energy_scale= 420
    t= energy_scale
    mu=0.11*t
    tp=-0.19*t
    tpp=0.095*t
    tppp=0.02*t
    tz=-0.02*t
    tzp=-0.025*t
    tzpp=0.005*t

    e_xy = - 2*t*(np.cos(a*kx) + np.cos(b*ky)) - 4*tp*np.cos(a*kx)*np.cos(b*ky) - 2*tpp*(np.cos(2*a*kx) + np.cos(2*b*ky)) - 4*tppp*(np.cos(2*a*kx)*np.cos(b*ky) + np.cos(a*kx)*np.cos(2*b*ky))
    e_z = - 2*tz*(np.cos(a*kx) - np.cos(b*ky))**2*np.cos(c*kz/2)*np.cos(a*kx/2)*np.cos(b*ky/2) + 2*tzp*np.sin(a*kx/2)*np.sin(b*ky/2)*np.cos(a*kx/2)*np.cos(b*ky/2) + 1*tzpp*(np.sin(2*a*kx) + np.sin(2*b*ky))*np.cos(a*kx/2)*np.cos(b*ky/2)

    return mu + e_xy + e_z

def NdLSCO_dispersion(kx,ky,kz):
    a =  3.75
    b =  3.75
    c =  13.2
    energy_scale = 160
    
    t =  energy_scale
    mu = -0.82439881*t
    tp = -0.13642799*t
    tpp = 0.06816836*t
    tz = 0.06512192*t

    return - mu - 2*t*(np.cos(a*kx) + np.cos(b*ky)) - 4*tp*np.cos(a*kx)*np.cos(b*ky) - 2*tpp*(np.cos(2*a*kx) + np.cos(2*b*ky)) - 2*tz*(np.cos(a*kx)  - np.cos(b*ky))**2*np.cos(a*kx/2)*np.cos(b*ky/2)*np.cos(c*kz/2)

# cif_file = "Mapping_to_cube_and_back_approach/Calculating_Conductivity_in_fractional_space/LaNdCuO4.cif"
cif_file = "Mapping_to_cube_and_back_approach/Calculating_Conductivity_in_fractional_space/Nd2CuO4.cif"
# # cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
kf, dkf = marching_cubes_fractional_space(cif_file,NCCO_dispersion,0,density_points=20,Visualize_fracspace=False,translate=False)


# #### Ratio of areas : 0.5473258850041711

np.save('Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\kf.npy',kf)
np.save('Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\dkf.npy',dkf)