from Overrides_for_testing import BandStructure_FractionalSpace


params = {
"band_name": "NCCO",
"a": 3.94,
"b": 3.94,
"c": 12.05,
"energy_scale": 420,
"band_params":{"mu":0.11,
               "t": 1,
               "tp":-0.19,
               "tpp":0.095,
               "tppp":0.02,
               "tz":-0.02,
               "tzp":-0.025,
               "tzpp":0.005},
"res_xy": 15,
"res_z": 10,
"tight_binding": "- 2*t*(cos(a*kx) + cos(b*ky))" +\
              "- 4*tp*cos(a*kx)*cos(b*ky)" +\
              "- 2*tpp*(cos(2*a*kx) + cos(2*b*ky))" +\
              "- 4*tppp*(cos(2*a*kx)*cos(b*ky) + cos(a*kx)*cos(2*b*ky))" +\
                "- 2*tz*(cos(a*kx) - cos(b*ky))**2*cos(c*kz/2)*cos(a*kx/2)*cos(b*ky/2)" +\
             "+ 2*tzp*sin(a*kx/2)*sin(b*ky/2)*cos(a*kx/2)*cos(b*ky/2)" +\
             "+ 1*tzpp*(sin(2*a*kx) + sin(2*b*ky))*cos(a*kx/2)*cos(b*ky/2)",

"cif_file" : "Mapping_to_cube_and_back_approach/Comparison_with_direct_rectangular_meshgrid/3D_plots_sent_19-07-24/Nd2CuO4.cif"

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