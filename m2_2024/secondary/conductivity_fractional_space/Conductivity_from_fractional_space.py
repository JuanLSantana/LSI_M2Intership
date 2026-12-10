#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
import numpy as np
import numpy as np
from numpy import cos, sin, pi, exp, sqrt, arctan2, cosh, arccosh
from scipy.integrate import odeint
from scipy.constants import Boltzmann, hbar, elementary_charge, physical_constants
###%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#~~~~~~~~~~~~~~ Matrix to change reciprocal - fractional #~~~~~~~~~~~~~~~~~~~
from pymatgen.core.structure import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
structure = Structure.from_file(cif_file)
sga = SpacegroupAnalyzer(structure)
prim = sga.get_primitive_standard_structure()

def R(theta):
    theta = np.radians(theta)
    return [[np.cos(theta),-np.sin(theta),0],[np.sin(theta),np.cos(theta),0],[0,0,1]]


reciprocal_lattice = prim.lattice.reciprocal_lattice
prim_basis = reciprocal_lattice.matrix

U = np.matmul(prim_basis,R(90)).T


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#~~~~~~~~~ Loading Fermi vector and velocity ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### In fractional space
kf = np.load('Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\kf.npy')
dkf = np.load('Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\dkf.npy')
vf = np.load("Mapping_to_cube_and_back_approach/Calculating_Conductivity_in_fractional_space/vf.npy")

## In reciprocal space
kf_reciprocal = np.load('Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\kf_reciprocal.npy')
dkf_reciprocal = np.load('Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\dkf_reciprocal.npy')
vf_reciprocal = np.load("Mapping_to_cube_and_back_approach/Calculating_Conductivity_in_fractional_space/vf_reciprocal.npy")

#~~~~~~~~~~~~~~~~~~~~~ constants ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~4
## Units ////////
meV = physical_constants["electron volt"][0] * 1e-3 # 1 meV in Joule
Angstrom = 1e-10 # 1 A in meters
picosecond = 1e-12 # 1 ps in seconds

## Constant //////
hbar = hbar # m2 kg / s
e = elementary_charge # C
kB = Boltzmann # J / K
kB = kB / meV # meV / K

## This coefficient takes into accound all units and constant to prefactor the movement equation
units_move_eq =  e * Angstrom**2 * picosecond * meV / hbar**2

## This coefficient takes into accound all units and constant to prefactor Chambers formula
units_chambers = 2 * e**2 / (2*pi)**3 * meV * picosecond / Angstrom / hbar**2
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Time parameters
N_time = 100
time_max = 15  # in picoseconds
_N_time = N_time # number of steps in time
dtime = time_max / N_time
time_array = np.arange(0, time_max, dtime)
dtime_array =  np.append(0, dtime * np.ones_like(time_array))[:-1] # integrand 
len_t = time_array.shape[0]
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#!!!!!!!!! NO MAGNETIC FIELD, TEMPERATURE 0 !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
def conductivity(kf,dkf,vf,tau=1):
    kft, vft = solve_movement(kf,vf)
    t_o_tau = t_o_tau_func(tau)
    ##~~~~~~~~~~~~~~~~ Density of States ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    dos_k = 1 / sqrt(vf[0,:]**2 + vf[1,:]**2 +vf[2,:]**2)
    
    sigma = chambers_func(dos_k,dkf,kft,vft,t_o_tau)
    return sigma


def solve_movement(kf,vf):
    
    len_kf = kf.shape[1]
    len_vf = vf.shape[1]
    kft = np.empty((3, len_kf, 1), dtype = np.float64)
    vft = np.empty((3, len_vf, 1), dtype = np.float64)
    kf0, kf1, kf2 = (kf[0, :], kf[1, :],
                     kf[2, :])
    kft[0, :, 0], kft[1, :, 0], kft[2, :, 0] = kf0, kf1, kf2

    vf0, vf1, vf2 = (vf[0, :], vf[1, :],
                     vf[2, :])
    vft[0, :, 0], vft[1, :, 0], vft[2, :, 0] = vf0, vf1, vf2
    print(vft[:,:,0])
    return kft, vft

def t_o_tau_func(tau):
    ### Could be function of kft, vft in general
    tau = tau
    gamma_0 = 1/tau
    return gamma_0

def chambers_func(dos_k, dkf, kft,vft,t_o_tau, frac = False):
    """ Index i and j represent x, y, z = 0, 1, 2
    for example, if i = 0 and j = 1 : sigma[i,j] = sigma_xy """
    
    # coeff_tot = sigma_epsilon(bandObject.dos_k,bandObject.dkf,kft, vft,t_o_tau)
    velocity_product = np.einsum('ji,ki->jki', vft[:, :, 0], vft[:, :, 0] * (1 / t_o_tau))
    print(velocity_product)
    sigma = (units_chambers*np.sum(dkf * dos_k * velocity_product, axis=2))
    # if frac:
    #     sigma = np.matmul(U,sigma,U)
    return sigma

sigma = conductivity(kf,dkf,vf,tau = 1/5)
print("\n sigma_fractional space : \n",sigma, "\n")

sigma_r = conductivity(kf_reciprocal,dkf_reciprocal,vf_reciprocal)
print("\n sigma reciprocal space : \n",sigma_r)

# # #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%5

# print("Area units in fractional space : ", dkf)
# print("Area units in reciprocal space : ", dkf_reciprocal)