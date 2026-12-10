import numpy as np
from numpy import pi, deg2rad, linalg
from cuprates_transport.bandstructure import BandStructure
from cuprates_transport.conductivity import Conductivity
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import matplotlib as mpl
from cuprates_transport.bandstructure_plotting import figDiscretizeFS3D, figDiscretizeFS2D, figMultipleFS2D
import math as mth
import runpy
from cuprates_transport.admr import ADMR
##<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<#

mpl.rcdefaults()
mpl.rcParams['font.size'] = 12. # change the size of the font in every figure
mpl.rcParams['font.family'] = 'Arial' # font Arial in every figure
mpl.rcParams['axes.labelsize'] = 12.
mpl.rcParams['xtick.labelsize'] = 12
mpl.rcParams['ytick.labelsize'] = 12
mpl.rcParams['xtick.direction'] = "in"
mpl.rcParams['ytick.direction'] = "in"
mpl.rcParams['xtick.top'] = True
mpl.rcParams['ytick.right'] = True
mpl.rcParams['xtick.major.width'] = 0.6
mpl.rcParams['ytick.major.width'] = 0.6
mpl.rcParams['axes.linewidth'] = 0.6 # thickness of the axes lines
mpl.rcParams['pdf.fonttype'] = 3  # Output Type 3 (Type3) or Type 42 (TrueType), TrueType allows
                                    # editing the text in illustrator
 
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~44


## Simple Cubic:
#### NN, tz == t
# "e_xy" :   "-2*t*cos(a*kx) -2*t*cos(ky*b)",
# "e_z" : "-2*tz*cos(c*kz)",
#### Up to 3rd nn: tz == t
# "e_xy" :   "-2*t*cos(a*kx) -2*t*cos(ky*b) - 4*tp*cos(kx*a)*cos(ky*b)",
# "e_z" : "tz*(-2 - 4*tp/tz*cos(kx*a) - 4*tp/tz*cos(ky*b) - 8*tpp/tz*cos(kx*a)*cos(ky*b))*cos(kz*c)",

## Face centered:
#### NN, tz ==  t
# "e_xy" : "-4*t*cos(kx*a/2)*cos(ky*b/2)"
# "e_z" : "-4*tz*cos(kz*c/2)*cos(ky*b/2) -4*tz*cos(kx*a/2)*cos(kz*c/2)""




## ADMR absolute AMPGO /////////////////////////////////////////////////////
## The idea is to see how general the program is: Cubic Lattice first
params = {
    "band_name": "Try_out",
    "a": 1,
    "b": 1,
    "c": 1,
    "energy_scale": 100,
    "band_params":{ "mu":1e-6, "t": 1, "tp":0.3, "tpp":0.1,"tz":0.1},
    "res_xy": 25,
    "res_z": 10,
    "N_time": 1000,
    "Bamp": 40,
    "gamma_0": 15,
    "gamma_k": 25,
    "power": 1,
    "e_xy" :   "-2*t*cos(a*kx) -2*t*cos(ky*b)",
    "e_z" : "-2*tz*cos(c*kz)",
}

## Create Bandstructure object
# bandObject = BandStructure(**params)

# # # ## Discretize Fermi surface
# bandObject.runBandStructure(printDoping=False)
# bandObject.figDiscretizeFS2D(kz=0 ,Visualize_Velocity=False)
# bandObject.figMultipleFS2D()
# bandObject.figDiscretizeFS3D(show_veloticites=False,Tight_to_1BZ = True)

# # ## Compute conductivity
# condObject = Conductivity(bandObject, **params)
# condObject.runTransport()

# # condObject.figScatteringColor(kz = np.zeros(501))
# # condObject.omegac_tau_func()
# # print("omega_c * tau = " + "{:.3f}".format(condObject.omegac_tau))
# # condObject.figOnekft()
# # condObject.figScatteringPhi(kz=0)
# # # condObject.figScatteringPhi(kz=pi/bandObject.c)
# # # condObject.figScatteringPhi(kz=2*pi/bandObject.c)

# ## MR at B = 45 T
# sigma = condObject.sigma
# rho = linalg.inv(sigma).transpose()
# rhoxx = rho[0,0]
# rhoxy = rho[0,1]
# rhozz = rho[2,2]
# print("1band-------------")
# print("rhoxx =", rhoxx*1e8, "uOhm.cm")
# print("rhozz =", rhozz*1e5, "mOhm.cm")
# print("RH =", rhoxy * 1e9 / params["Bamp"], "mm^3 / C")



# # ## MR
# B_array = np.arange(0.1, 45, 3)
# rhoxx = []
# for B in B_array:
#     condObject.Bamp = B
#     condObject.runTransport()
#     rho = linalg.inv(condObject.sigma).transpose()
#     rhoxx += [rho[0,0]]
    # print("rhoxx =", rhoxx*1e8, "uOhm.cm")
# a = 1e-16
# plt.scatter(B_array,rhoxx)
# plt.scatter(B_array,a*B_array**2,c="r")
# plt.grid()
# plt.show()


# # ADMR
def generate_ADMR(params,Btheta= np.arange(0.1, 120, 5)):



    # print("gamma : " + str(params["band_params"]["gamma_k"]))
    bandObject = BandStructure(**params)
    bandObject.march_square = True
    bandObject.runBandStructure(printDoping=False)
    
    condObject = Conductivity(bandObject, **params)
    condObject.runTransport()

    admrObj = ADMR([condObject], **params) 
    admrObj.runADMR()
    admrObj.figADMR()
    # rhozz = []
    # for theta in Btheta:
    #     condObject.Btheta = theta
    #     condObject.runTransport()
    #     rho = linalg.inv(condObject.sigma).transpose()
    #     rhozz += [rho[2,2]]
        
        # print("rhozz =", rhozz*1e5, "mOhm.cm")
    # print("Inside function : ", rhozz)
    return admrObj.rhozz_array

# mu = np.linspace(-4.1,-3.8,5)
# mu = [-4,-3,-0.2,0.2,3,3.79,4.15]
# mu = [3.4,3.75,3.95,4,4.15,4.19]
mu = [-3.5]
# B = [41.5]
# # tz = [1e-5,0.03,0.1,0.3]
tz = [0.1]
power  = [0,1,3,10]
Btheta = np.arange(80, 210, 5)
# # Btheta = [90,135,180]
# # B = np.linspace(40)
params["Bphi_array"] = [0]
params["Btheta_min"] = 80
params["Btheta_max"] = 210
params["Btheta_step"] = 5


rhoz = np.ndarray([len(tz),len(Btheta)])

# for i,ef in enumerate(mu):
#     params["band_params"]["nu_k"] = ef
#     # params["Bamp"] = field  
#     rhoz[i,:] = generate_ADMR(params,Btheta)
params["Bphi"] = 17


for i,t in enumerate(tz):
    params["band_params"]["tz"] = t
    # params["Bamp"] = field
    print("tz : " + str(t))
    generate_ADMR(params,Btheta)

    

# for i,ef in enumerate(mu):

#     params["band_params"]["mu"] = ef
    
#     for j,t in enumerate(nu):
#         params["Bamp"] = t
#         print("mu : " + str(ef) + " , nu = " + str(t))
#         rhoz[i,j] = generate_ADMR(params,Btheta)[0]


with open('rhozz.txt', 'w') as f:
    np.savetxt(f, tz, fmt='%12e')
    f.write('---\n') 
    np.savetxt(f, Btheta, fmt='%12e')
    f.write('---\n') 
    np.savetxt(f, rhoz.flatten(), fmt='%12e')
# #     f.write('---\n')                                  # Separate the arrays with a newline
# #     np.savetxt(f, MR.flatten().T, fmt='%12e')
# #     f.write('---\n')                                  # Separate the arrays with a newline
# #     np.savetxt(f, RH.flatten().T, fmt='%12e')
# #     f.write('---\n')                                  # Separate the arrays with a newline
# #     np.savetxt(f, rhoz.flatten().T, fmt='%12e')


# # To run a script file
#runpy.run_path('Code\Visualizer.py')#










## ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ MR ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

def parabolic(x, a, b, c):
    return a * x**2 +b*x + c

# Function to perform the fit
def fit_parabola(x_data, y_data):
    # Initial guesses for the parameters
    initial_guess = [1,1, 1]
    
    # Perform the curve fitting
    params, params_covariance = curve_fit(parabolic, x_data, y_data, p0=initial_guess)
    
    # Print the fitting parameters
    # print("Fitted parameters:")
    # print("a =", params[0])
    # print("b =", params[1])
    # print("c =", params[2])

    # Plotting the data and the fit
    # plt.figure(figsize=(8, 6))
    # plt.scatter(x_data, y_data, label='Data')
    # plt.plot(x_data, parabolic(x_data, *params), label='Fitted function', color='red')
    # plt.legend()
    # plt.title('Parabolic Fit')
    # plt.xlabel('Magnetic Field')
    # plt.ylabel(r'$\rho_{xx}$')
    # plt.grid(True)
    # plt.show()

    return params

# fit_parabola(B_array,rhoxx)

def generate_MR(params,Visualize = False):
    ## Create Bandstructure object

    bandObject = BandStructure(**params)

    ## Discretize Fermi surface
    bandObject.runBandStructure(printDoping=False)
    if Visualize == True:
        bandObject.figDiscretizeFS2D()

    condObject = Conductivity(bandObject, **params)
    condObject.runTransport()
    sigma = condObject.sigma
    rho = linalg.inv(sigma).transpose()

    return rho[0,0], rho[0,1], rho[2,2] 

# mu = [-5.999, -5.99,-5.95,-5.9,-5.75,-5.5]
# mu = np.linspace(-5.5,5.5,20)
# mu = [-3.5]

# # B = [40]
# B = np.linspace(1e-6,25,20)

# cuad_par = []
# lin_par = []
# ctant_par = []

# MR = np.ndarray([len(mu),len(B)])
# RH = np.ndarray([len(mu),len(B)])
# rhoz = np.ndarray([len(mu),len(B)])

# for i,ef in enumerate(mu):

#     params["band_params"]["mu"] = ef
    
#     for j,field in enumerate(B):
#         params["Bamp"] = field
#         print("mu : " + str(ef) + " , B = " + str(field))
#         MR[i,j], RH[i,j], rhoz[i,j] = generate_MR(params)
#         RH[i,j] = - RH[i,j]/field
        # print("RH : ", RH[i,j])
    # coeffs = fit_parabola(B,MR[i,:])
    # cuad_par += [coeffs[0]]
    # lin_par   += [coeffs[1]] 
    # ctant_par += [coeffs[2]]

# print(MR.flatten())
# combined_array = np.column_stack((np.array(mu), np.array(B), MR.flatten(), RH.flatten()))
# print(combined_array)
# # Save the combined array to a .txt file, each array as a column
# np.savetxt('rho.txt', combined_array, fmt='%.12e %.12e %.12e %.12e')
# print(MR)

# with open('rho.txt', 'w') as f:
#     np.savetxt(f, mu, fmt='%.2f')
#     f.write('---\n')  # Unique delimiter
#     np.savetxt(f, B, fmt='%.2f')
#     f.write('---\n')                                  # Separate the arrays with a newline
#     np.savetxt(f, MR.flatten().T, fmt='%12e')
#     f.write('---\n')                                  # Separate the arrays with a newline
#     np.savetxt(f, RH.flatten().T, fmt='%12e')
#     f.write('---\n')                                  # Separate the arrays with a newline
#     np.savetxt(f, rhoz.flatten().T, fmt='%12e')


# with open('rho.txt', 'w') as f:

#     np.savetxt(f, np.array(mu).T, fmt='%12e')
#     f.write('\n')
#     np.savetxt(f, np.array(B).T,  fmt='%12e')
#     f.write('\n')                                  # Separate the arrays with a newline
#     np.savetxt(f, MR.flatten().T, fmt='%12e')
#     f.write('\n')                                  # Separate the arrays with a newline
#     np.savetxt(f, RH.flatten().T, fmt='%12e')

