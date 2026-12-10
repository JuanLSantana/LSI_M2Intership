import numpy as np
from numpy import cos, sin, sqrt
import sympy as sp
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

def PdCoO2_dispersion(kx,ky,kz):
    """
    Simple dispersion from ARPES
    """
    energy_scale = -789
    mu = -0.0#"mu":-0.35,
    t = energy_scale  #'t' : 1.0 ,
    tp = 0.192/(energy_scale*1e-3)*t   #'tp' : -0.044344122151911115 ,
    tpp = 0.4/(energy_scale*1e-3)*t  #'tpp' : -0.1325595408156171 ,
    tppp =  0#0.0020714352142975996 ,
    tz = 0.001*t
    a = 2.86
    b = 2.86
    c = 17.87
    return -mu + t*(2*sp.cos(sp.sqrt(3)/2*a*kx)*sp.cos(1/2*b*ky) + sp.cos(b*ky)) + tp*(2*sp.cos(sp.sqrt(3)/2*a*kx)*sp.cos(3/2*b*ky) + sp.cos(sp.sqrt(3)*a*kx)) + tpp + tz

def free_e(kx,ky,kz):
    mu = 0
    t = 1000
    return mu + t*(kx**2+ky**2)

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

    return - mu - 2*t*(sp.cos(a*kx) + sp.cos(b*ky)) - 4*tp*sp.cos(a*kx)*sp.cos(b*ky) - 2*tpp*(sp.cos(2*a*kx) + sp.cos(2*b*ky)) - 2*tz*(sp.cos(a*kx)  - sp.cos(b*ky))**2*sp.cos(a*kx/2)*sp.cos(b*ky/2)*sp.cos(c*kz/2)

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

    e_xy = - 2*t*(sp.cos(a*kx) + sp.cos(b*ky)) - 4*tp*sp.cos(a*kx)*sp.cos(b*ky) - 2*tpp*(sp.cos(2*a*kx) + sp.cos(2*b*ky)) - 4*tppp*(sp.cos(2*a*kx)*sp.cos(b*ky) + sp.cos(a*kx)*sp.cos(2*b*ky))
    e_z = - 2*tz*(sp.cos(a*kx) - sp.cos(b*ky))**2*sp.cos(c*kz/2)*sp.cos(a*kx/2)*sp.cos(b*ky/2) + 2*tzp*sp.sin(a*kx/2)*sp.sin(b*ky/2)*sp.cos(a*kx/2)*sp.cos(b*ky/2) + 1*tzpp*(sp.sin(2*a*kx) + sp.sin(2*b*ky))*sp.cos(a*kx/2)*sp.cos(b*ky/2)

    return mu + e_xy + e_z

x, y, z = sp.symbols('x y z')

e = sp.sympify(NCCO_dispersion(x, y, z))


# Compute the partial derivatives
de_dx = sp.diff(e, x)
de_dy = sp.diff(e, y)
de_dz = sp.diff(e, z)

# Convert the symbolic expressions to lambda functions
vx = sp.lambdify((x, y, z), de_dx, 'numpy')
vy = sp.lambdify((x, y, z), de_dy, 'numpy')
vz = sp.lambdify((x, y, z), de_dz, 'numpy')

vx_vectorized = np.vectorize(vx)
vy_vectorized = np.vectorize(vy)
vz_vectorized = np.vectorize(vz)

# Define a function to evaluate the derivatives and return them in a NumPy array
def velocity(k_array):
    kx, ky, kz = k_array
    return np.array([vx_vectorized(kx, ky, kz), vy_vectorized(kx, ky, kz), vz_vectorized(kx, ky, kz)])

kf = np.load("Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\kf.npy")

# # print(kf.shape)
# # print("max kf_z in recipr_space",kf[2,:])
vf = velocity(kf)
# # print("max vf_z in recipr_space",vf[2,:])
    

kf_reciprocal = np.load("Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\kf_reciprocal.npy")


# # print("max kf_z by marc_cubes in recipr space", kf_reciprocal[2,:])
vf_reciprocal = velocity(kf_reciprocal)


# # print("max vf_z by marc_cubes in recipr space", vf_reciprocal[2,:])
np.save("Mapping_to_cube_and_back_approach/Calculating_Conductivity_in_fractional_space/vf.npy",vf)
np.save("Mapping_to_cube_and_back_approach/Calculating_Conductivity_in_fractional_space/vf_reciprocal.npy",vf_reciprocal)