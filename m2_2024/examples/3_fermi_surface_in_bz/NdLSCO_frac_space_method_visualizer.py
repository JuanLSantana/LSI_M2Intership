from Overrides_for_testing import BandStructure_FractionalSpace


params = {
    "band_name": "Nd-LSCO",
    "a": 3.99,
    "b": 3.99,
    "c": 12.51,
    "energy_scale": 160,
    # "band_params":{"mu":-0.82439881, "t": 1, "tp":-0.13642799, "tpp":0.06816836, "tz":0.0614644},
    "res_xy": 70,
    "res_z": 70,
    "cif_file" : "Mapping_to_cube_and_back_approach/Comparison_with_direct_rectangular_meshgrid/3D_plots_sent_19-07-24/LaNdCuO4.cif"
    # "cif_file" : "Mapping_to_cube_and_back_approach/Comparison_with_direct_rectangular_meshgrid/3D_plots_sent_19-07-24/Nd2CuO4.cif"
    } 

## !!!!!!!!!! When calling BandStructure_FractionalSpace, use params. Do not use **params, this is work in progress !!!!!!!!!!!!!!! 
bandObject = BandStructure_FractionalSpace(params)

## To visualize, set Visualize = True (default is False), this shows the reciprocal space surface without translation to first BZ #############3
# bandObject.runBandStructure(Visualize=True)

# ## To visualize the fractional space, set rotate = False (default is True) ##################
# #!!!!!!!!!! Attention, this also modifies kf's !!!!!!!!!!!!!!!!!!!!!!!!!!!!
# bandObject.runBandStructure(Visualize=True,rotate=False)

## To visualize the reciprocal space inside the first BZ, set rotate = False (default is True) and translate = True (default is False) ########
#!!!!!!!!!! Attention, this also modifies kf's !!!!!!!!!!!!!!!!!!!!!!!!!!!!
bandObject.res_xy = 50
bandObject.res_z = 40
bandObject.runBandStructure(Visualize=True,rotate=True,translate=True)