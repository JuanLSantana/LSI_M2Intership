from Overrides_for_testing import BandStructure_FractionalSpace


energy_scale = -789
e = "t*(2*cos(sqrt(3)/2*a*kx)*cos(1/2*b*ky) + cos(b*ky)) + tp*(2*cos(sqrt(3)/2*a*kx)*cos(3/2*b*ky) + cos(sqrt(3)*a*kx)) + tpp"
params = {
    "band_name": "Try_out",
    "a": 2.86,
    "b": 2.86,
    "c": 17.87,
    "energy_scale":energy_scale,#-476.83964665736966,
    "band_params":{
                    "mu" : -0.0, 
                    "t" : 1 ,
                    "tp" : 0.192/(energy_scale*1e-3),
                    "tpp" : 0.4/(energy_scale*1e-3),
                    'tz' : 0.01,
    },
"res_xy": 52,
"res_z": 50,
"N_time": 1000,
"Bamp": 1,
"gamma_0": 2,
"gamma_k": 0.,
"power": 0,
"T" : 0,
"tight_binding" : "mu + " + e + " + tz*cos(c*kz)",
"cif_file" : "cif_files/CoPdO2_Prim_Cell.cif",
}

## !!!!!!!!!! When calling BandStructure_FractionalSpace, use params. Do not use **params, this is work in progress !!!!!!!!!!!!!!! 
bandObject = BandStructure_FractionalSpace(params)

## To visualize, set Visualize = True (default is False), this shows the reciprocal space surface without translation to first BZ #############3
bandObject.runBandStructure(Visualize=True)

## To visualize the fractional space, set rotate = False (default is True) ##################
#!!!!!!!!!! Attention, this also modifies kf's !!!!!!!!!!!!!!!!!!!!!!!!!!!!
bandObject.runBandStructure(Visualize=True,rotate=False)

## To visualize the reciprocal space inside the first BZ, set rotate = False (default is True) and translate = True (default is False) ########
#!!!!!!!!!! Attention, this also modifies kf's !!!!!!!!!!!!!!!!!!!!!!!!!!!!
bandObject.res_xy = 50
bandObject.res_z = 40
bandObject.runBandStructure(Visualize=True,rotate=True,translate=True)