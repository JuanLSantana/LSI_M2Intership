import numpy as np
from skimage.measure import marching_cubes
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection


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


def PdCoO2_dispersion(kx,ky,kz):
    """
    Simple dispersion from ARPES
    """
    energy_scale = -789
    
    t = energy_scale  #'t' : 1.0 ,
    mu = 0.75*np.abs(t)
    tp = 0.192/(energy_scale*1e-3)*t   #'tp' : -0.044344122151911115 ,
    tpp = 0.4/(energy_scale*1e-3)*t  #'tpp' : -0.1325595408156171 ,
    tppp =  0#0.0020714352142975996 ,
    tz = 0.001*t
    a = 2.86
    b = 2.86
    c = 17.87
    return mu + t*(2*np.cos(np.sqrt(3)/2*a*kx)*np.cos(1/2*b*ky) + np.cos(b*ky)) + tp*(2*np.cos(np.sqrt(3)/2*a*kx)*np.cos(3/2*b*ky) + np.cos(np.sqrt(3)*a*kx)) + tpp + tz

def free_e(kx,ky,kz):
    mu = 0
    t = 1000
    return mu + t*(kx**2+ky**2) 

def marching_cubes_noBZ_considerations(cif_file,e,epsilon,res_xy = 30,res_z = 30,Visualize=False):

    sga = SpacegroupAnalyzer(Structure.from_file(cif_file))
    prim = sga.get_primitive_standard_structure()
    # a = prim.lattice.a
    # b = prim.lattice.b
    # c = prim.lattice.c

    ## NdLSCO:
    # a =  3.75
    # b =  3.75
    # c =  13.2
    ## NCCO:
    a =  3.94
    b =  3.94
    c =  12.05

    ## PdCoO2:
    # a = 2.86
    # b = 2.86
    # c = 17.87
    
    kx = np.linspace(-np.pi/a,np.pi/a,res_xy) ## Enough to fit the 1st BZ
    ky = np.linspace(-np.pi/b,np.pi/b,res_xy)
    kz = np.linspace(-np.pi/c,np.pi/c,res_z) ## Tight to the 1st BZ boundaries

    kgrid = np.meshgrid(kx,ky,kz)

    e_3D = e(*kgrid)

    verts, faces, _,_ = marching_cubes(e_3D,level=epsilon, spacing=(kx[1]-kx[0],ky[1]-ky[0],kz[1]-kz[0]),method='lewiner')

    # Recenter the Fermi surface after Marching Cube in the center of the fractional space BZ
    verts[:,0] = verts[:,0] - kx[-1]
    verts[:,1] = verts[:,1] - ky[-1]
    verts[:,2] = verts[:,2] - kz[-1]

    if Visualize:
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

        # Create a Poly3DCollection from the vertices and faces
        mesh = Poly3DCollection(verts[faces])
        mesh.set_edgecolor('k')
        print_BZ(ax,prim.lattice.get_brillouin_zone(),alpha=.1)
        ax.add_collection3d(mesh)
        # plot_cube_faces(ax)

        ax.set_xlim(-1.5, 1.5)
        ax.set_ylim(-1.5, 1.5)
        ax.set_zlim(-1.5, 1.5)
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

    return verts.transpose(), dkf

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
# cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
cif_file = "Mapping_to_cube_and_back_approach/Calculating_Conductivity_in_fractional_space/Nd2CuO4.cif"
kf, dkf = marching_cubes_noBZ_considerations(cif_file,NCCO_dispersion,0,Visualize=True)

#
np.save('Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\kf_reciprocal.npy',kf)

np.save('Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\dkf_reciprocal.npy',dkf)

