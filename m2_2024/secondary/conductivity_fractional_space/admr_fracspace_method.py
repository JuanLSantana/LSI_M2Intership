from Overrides_for_testing import BandStructure_FractionalSpace
from cuprates_transport.bandstructure import BandStructure
import time as time
from cuprates_transport.conductivity import Conductivity
from cuprates_transport.admr import ADMR

e_xy_nn = "t*(cos(a*ky) + cos(sqrt(3)*a*kx/2 - a*ky/2) + cos(-sqrt(3)*a*kx/2 - a*ky/2))"
e_xy_2nn = "tp*(cos(sqrt(3)*a*kx) + cos(sqrt(3)*a*kx/2 - 3*a*ky/2) + cos(-sqrt(3)*a*kx/2 - 3*a*ky/2))"
e_xy_3nn = "tpp*(cos(2*a*ky) + cos(sqrt(3)*a*kx - a*ky) + cos(-sqrt(3)*a*kx - a*ky))"
e_xy_4nn = "tppp*(cos(sqrt(3)*a*kx/2 - 5*a*ky/2) + cos(sqrt(3)*a*kx/2 + 5*a*ky/2) + cos(sqrt(3)*a*kx - 2*a*ky) + cos(sqrt(3)*a*kx + 2*a*ky) + cos(3*sqrt(3)*a*kx/2 - a*ky/2) + cos(3*sqrt(3)*a*kx/2+a*ky/2))"

e_z_nn = "tz*(cos(sqrt(3)*a*kx/3+c*kz/3) + cos(-sqrt(3)*a*kx/6+a*ky/2+c*kz/3) + cos(-sqrt(3)*a*kx/6-a*ky/2+c*kz/3))"
e_z_2nn = "tzp*(cos(-2*sqrt(3)*a*kx/3+c*kz/3) + cos(sqrt(3)*a*kx/3 - a*ky + c*kz/3) + cos(sqrt(3)*a*kx/3+a*ky + c*kz/3))"

tight_binding = e_xy_nn + ' + ' + e_xy_2nn + ' + ' + e_xy_3nn + ' + ' + e_xy_4nn + ' + ' + e_z_nn + ' + ' + e_z_2nn

energy_scale = -789
# e = "t*(2*cos(sqrt(3)/2*a*kx)*cos(1/2*b*ky) + cos(b*ky)) + tp*(2*cos(sqrt(3)/2*a*kx)*cos(3/2*b*ky) + cos(sqrt(3)*a*kx)) + tpp"
params = {
    "band_name": "Try_out",
    "a": 2.86,
    "b": 2.86,
    "c": 17.87,
    "energy_scale":energy_scale,#-476.83964665736966,
    "band_params":{
                    # "mu" : -0.0, 
                    # "t" : 1 ,
                    # "tp" : 0.192/(energy_scale*1e-3),
                    # "tpp" : 0.4/(energy_scale*1e-3),
                    # 'tz' : 0.01,

                    #~~~~~~~~~~~~~~~~ 
                    "mu":-0.35,
                    "t" : 1 ,   
                    'tp' : -0.044344122151911115 ,
                    'tpp' : -0.1325595408156171 ,
                    'tppp' : 0.0020714352142975996 ,
                    'tz' : 0.01,
                    'tzp' : 0.005,
    },
"res_xy": 50,
"res_z": 50,
"N_time": 500,
"Bamp": 41.5,
"gamma_0": 2,
"gamma_k": 0.,
"power": 0,

"T" : 0,
"tight_binding" : 'mu + ' + tight_binding,#"mu + " + e + " + tz*cos(c*kz)",
"cif_file" : "Code\CoPdO2.cif",

"Btheta_min": 60,
"Btheta_max": 220,
"Btheta_step": 2,
"Bphi_array" : [0] 
}

start_time = time.time()
bandObject = BandStructure_FractionalSpace(params)
bandObject.runBandStructure(Visualize=False)

condObject = Conductivity(bandObject, **params)
condObject.runTransport()
admrObj = ADMR([condObject], **params) 
admrObj.runADMR()
print(f"Simulation done in {time.time() - start_time:.2f} seconds")
admrObj.figADMR(fig_save=False)

start_time = time.time()
bandObject = BandStructure(**params)
bandObject.runBandStructure()

condObject = Conductivity(bandObject, **params)
condObject.runTransport()
admrObj = ADMR([condObject], **params) 
admrObj.runADMR()
print(f"Simulation done in {time.time() - start_time:.2f} seconds")
admrObj.figADMR(fig_save=False)