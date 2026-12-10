from numpy import pi, deg2rad
import numpy as np
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
from cuprates_transport.Overrides_for_testing import BandStructure_FractionalSpace
from scipy.constants import Boltzmann, hbar, elementary_charge, physical_constants, electron_mass
##<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<#

params = {
    "band_name": "Free electrons",
    "a": 1,
    "b": 1,
    "c": 1,
    "energy_scale": 1000,
    "band_params":{"mu":-1, "t": 1},
    "tight_binding": "mu + t*((kx)**2+(ky)**2 + (kz)**2)", #+ t*((kx+pi/a)**2+(ky-pi/b)**2) + t*((kx-pi/a)**2+(ky-pi/b)**2)",
    "res_xy": 50,
    "res_z": 50,
    "N_time": 1000,
    "T" : 0,
    "Bamp": 0.1,
    "gamma_0": 40.25,
    # "cif_file" : "cif_files\Si.cif"
}


## Units ////////
meV = physical_constants["electron volt"][0] * 1e-3 # 1 meV in Joule

hbar = hbar # m2 kg / s or J.s
e = elementary_charge # C
kB = Boltzmann # J / K
kB = kB / meV # meV / K
m0 = 9.1093837015e-31 # kg

a = params["a"]* 1e-10
c = params["c"]* 1e-10
## Volume between two planes in the unit cell
V = a**2 * (c / 2)



## Create Bandstructure object
bandObject = BandStructure(**params)
params["cif_file"] = "cif_files\Si.cif"
bandObject_fracspace = BandStructure_FractionalSpace(params)
## Discretize Fermi surface
bandObject.runBandStructure()
bandObject.figDiscretizeFS3D()



bandObject_fracspace.runBandStructure()
bandObject_fracspace.figDiscretizeFS3D()


kf = np.sqrt(bandObject.kf[0,0]**2+bandObject.kf[1,0]**2)/1e-10 # m
# vf = np.sqrt(bandObject.vf[0,0]**2+bandObject.vf[1,0]**2)*1e-10/hbar

m_star =hbar**2*kf**2/(2*np.abs(params["band_params"]["mu"]*params["energy_scale"]*meV))
print("m* = " + str(m_star/m0))
# bandObject.mass_func()
# print("m* = " + str(bandObject.mass))
# m_star = bandObject.mass * m0

carrier_density = bandObject.n / V # in m^-3


## Compute rhoxx and RH >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
condObject = Conductivity(bandObject, **params)
condObject.runTransport()
sigma_xx = condObject.sigma[0,0]


if params["Bamp"] != 0:
    sigma_xy = condObject.sigma[1,0]
    rho_xy = - sigma_xy / (sigma_xx**2 +sigma_xy**2)
    RH = rho_xy / params["Bamp"] * 1e9
    print("RH (Chambers) = " + str(np.round(RH, 5)) + " mm^3/C")
    RH = 1/ (carrier_density * - e) * 1e9
    print("RH (Drude) = ", str(np.round(RH, 5)) + " mm^3/C")

if params["Bamp"] != 0:
    rho_xx = sigma_xx / (sigma_xx**2 +sigma_xy**2) * 1e8
else:
    rho_xx = 1 / sigma_xx * 1e8
print("rho_xx (Chambers) = " + str(rho_xx) + " uOhm.cm")
rho_xx = m_star * params["gamma_0"] * 1e12 / (carrier_density*e**2)
print("rho_xx (Drude) = " + str(rho_xx*1e8) + " uOhm.cm")


## Compute Seebeck and T_F >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
## Seebeck from Chambers
condObject.T = 10
condObject.runTransport()
sigma = condObject.sigma
alpha = condObject.alpha
Sxx = alpha[0,0] / sigma[0,0] # V / K``
T_Fermi =  1 / (np.abs(Sxx)/condObject.T * 3 / np.pi**2 * elementary_charge / Boltzmann)
print("S/T (Chambers) = ", Sxx*1e6/condObject.T, "uV / K^2", "T_F =", T_Fermi, " K")

## Seebeck from formula derived
def calculate_fermi_temperature(n, m_star):
    # Constants
    hbar = 1.0545718e-34  # Reduced Planck's constant in J·s
    k_B = 1.380649e-23    # Boltzmann constant in J/K
    # Calculate the Fermi energy
    E_F = (hbar**2 / (2 * m_star)) * (3 * np.pi**2 * n)**(2/3)
    # Convert the Fermi energy to Fermi temperature
    T_F = E_F / k_B
    return T_F


T_Fermi_formula = calculate_fermi_temperature(carrier_density, m_star)
S_formula =  1 / (np.abs(T_Fermi_formula)/condObject.T * 3 / np.pi**2 * elementary_charge / Boltzmann)
print("S/T (Drude) = ", - S_formula/condObject.T*1e6, "uV / K^2", "T_F =", T_Fermi_formula, " K")


print( "############################################################################"
      )



kf_frac = np.sqrt(bandObject_fracspace.kf[0,0]**2+bandObject_fracspace.kf[1,0]**2)/1e-10 # m
# vf = np.sqrt(bandObject_fracspace.vf[0,0]**2+bandObject_fracspace.vf[1,0]**2)*1e-10/hbar

m_star =hbar**2*kf_frac**2/(2*np.abs(params["band_params"]["mu"]*params["energy_scale"]*meV))
print("m* = " + str(m_star/m0))
# bandObject_fracspace.mass_func()
# print("m* = " + str(bandObject_fracspace.mass))
# m_star = bandObject_fracspace.mass * m0

carrier_density = bandObject_fracspace.n / V # in m^-3


## Compute rhoxx and RH >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
condObject = Conductivity(bandObject_fracspace, **params)
condObject.runTransport()
sigma_xx = condObject.sigma[0,0]


if params["Bamp"] != 0:
    sigma_xy = condObject.sigma[1,0]
    rho_xy = - sigma_xy / (sigma_xx**2 +sigma_xy**2)
    RH = rho_xy / params["Bamp"] * 1e9
    print("RH (Chambers) = " + str(np.round(RH, 5)) + " mm^3/C")
    RH = 1/ (carrier_density * - e) * 1e9
    print("RH (Drude) = ", str(np.round(RH, 5)) + " mm^3/C")

if params["Bamp"] != 0:
    rho_xx = sigma_xx / (sigma_xx**2 +sigma_xy**2) * 1e8
else:
    rho_xx = 1 / sigma_xx * 1e8
print("rho_xx (Chambers) = " + str(rho_xx) + " uOhm.cm")
rho_xx = m_star * params["gamma_0"] * 1e12 / (carrier_density*e**2)
print("rho_xx (Drude) = " + str(rho_xx*1e8) + " uOhm.cm")


## Compute Seebeck and T_F >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
## Seebeck from Chambers
condObject.T = 10
condObject.runTransport()
sigma = condObject.sigma
alpha = condObject.alpha
Sxx = alpha[0,0] / sigma[0,0] # V / K``
T_Fermi =  1 / (np.abs(Sxx)/condObject.T * 3 / np.pi**2 * elementary_charge / Boltzmann)
print("S/T (Chambers) = ", Sxx*1e6/condObject.T, "uV / K^2", "T_F =", T_Fermi, " K")

## Seebeck from formula derived
def calculate_fermi_temperature(n, m_star):
    # Constants
    hbar = 1.0545718e-34  # Reduced Planck's constant in J·s
    k_B = 1.380649e-23    # Boltzmann constant in J/K
    # Calculate the Fermi energy
    E_F = (hbar**2 / (2 * m_star)) * (3 * np.pi**2 * n)**(2/3)
    # Convert the Fermi energy to Fermi temperature
    T_F = E_F / k_B
    return T_F


T_Fermi_formula = calculate_fermi_temperature(carrier_density, m_star)
S_formula =  1 / (np.abs(T_Fermi_formula)/condObject.T * 3 / np.pi**2 * elementary_charge / Boltzmann)
print("S/T (Drude) = ", - S_formula/condObject.T*1e6, "uV / K^2", "T_F =", T_Fermi_formula, " K")















