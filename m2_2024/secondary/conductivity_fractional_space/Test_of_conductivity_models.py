#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
import numpy as np
import matplotlib.pyplot as plt
import Generation_kf_dkf_fractional_space
import Generation_kf_dkf_reciprocal_space
import Conductivity_from_fractional_space
import Generation_Fermi_velocity
import os
from scipy.constants import m_e, e, k, hbar
# os.chdir('Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\Check_with_free_e_to_see_which_method_is_correct.py')

#!!!!!!!!!!! Don't go above mu = 2000 for the  free e dispersion, the surface gets out of the mesh and is no longer viable !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!1


def free_e(kx,ky,kz):
    mu = 0
    t = 1000
    return mu+ t*(kx**2+ky**2)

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



def PdCoO2_dispersion(kx,ky,kz):
    """
    Simple dispersion from ARPES
    """
    energy_scale = -789
    
    t = energy_scale  #'t' : 1.0 ,
    mu = 0 # 0.75*np.abs(t)#"mu":-0.35,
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

def generate_comparison(dispersion,mu,tau):
    # cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
    cif_file = "Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\LaNdCuO4.cif"
    # cif_file = "Mapping_to_cube_and_back_approach/Calculating_Conductivity_in_fractional_space/Nd2CuO4.cif"
    kf_rs, dkf_rs = Generation_kf_dkf_reciprocal_space.marching_cubes_noBZ_considerations(cif_file,dispersion,mu)

    kf_fs, dkf_fs = Generation_kf_dkf_fractional_space.marching_cubes_fractional_space(cif_file,dispersion,mu)

    vf_rs = Generation_Fermi_velocity.velocity(kf_rs)
    vf_fs = Generation_Fermi_velocity.velocity(kf_fs)

    sigma_rs = Conductivity_from_fractional_space.conductivity(kf_rs,dkf_rs,vf_rs,tau)
    sigma_fs = Conductivity_from_fractional_space.conductivity(kf_fs,dkf_fs,vf_fs,tau)


    # print("Directly from RS : ", sigma_rs)
    # print("In FS and transformed to RS : ", sigma_fs)

    diag_diff_rs = np.abs(sigma_rs[0,0]-sigma_rs[1,1])/sigma_rs[0,0]
    diag_diff_fs = np.abs(sigma_fs[0,0]-sigma_fs[1,1])/sigma_fs[0,0]

    off_diag_rs = sigma_rs[0,1]#np.abs(sigma_rs[0,1])
    off_diag_fs = sigma_fs[0,1]#np.abs(sigma_fs[0,1])
    return diag_diff_rs,diag_diff_fs, off_diag_rs,off_diag_fs

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# mu = [-1000,-500,-250,0,500,1000,1500,2000]
# mu = np.linspace(-1000,1800,100)
mu = np.linspace(-1250,1300,100)
diag_diff_rs  = []
diag_diff_fs = []
off_diag_rs = []
off_diag_fs = []

for m in mu:
    print(m)
    a, b, c, d = generate_comparison(PdCoO2_dispersion,m)
    diag_diff_rs  += [a]
    diag_diff_fs += [b]
    off_diag_rs += [c]
    off_diag_fs += [d]

fig, ax = plt.subplots(2,1, figsize = (6,5))

ax[0].plot(mu,diag_diff_rs,c ='b',marker = 'o',ls = '-',lw = 2,label = r"$ \|\Delta \sigma_{RS}\| / \sigma_{RS}^{xx}$")
ax[0].plot(mu,diag_diff_fs,c = 'r',marker = 'o',ls = '-',lw = 2,label = r"$\|\Delta \sigma_{FS}\| /\sigma_{FS}^{xx}$")

ax[1].plot(mu,off_diag_rs,c ='b',marker = 'D',ls = '-',lw = 2,label = r"$\sigma_{RS}^{xy}$")
ax[1].plot(mu,off_diag_fs,c = 'r',marker = 'D',ls = '-',lw = 2,label = r"$\sigma_{FS}^{xy}$")
ax[1].plot(mu,np.zeros_like(mu),c='k',ls = '--',lw = 1)

ax[1].set_xlabel(r"$\mu$")
ax[1].set_yscale('log')
ax[0].set_yscale('log')

fig.legend(loc='center right')
plt.show()
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## For free electron gas in 2D, from Drude model: sigma = n e**2/m_e * tau. In our case tau = 1, then n = sigma*m_e/e**2
## From the free electron dispersion, integrating up to the Fermi energy, n = k_F**2/4pi*c
c = 6.1828814861553365 # Anstromg
def generate_density_comparison(dispersion,mu,tau):
    # cif_file = "cif_files\CoPdO2_Prim_Cell.cif"
    cif_file = "Mapping_to_cube_and_back_approach\Calculating_Conductivity_in_fractional_space\LaNdCuO4.cif"
    # cif_file = "Mapping_to_cube_and_back_approach/Calculating_Conductivity_in_fractional_space/Nd2CuO4.cif"
    kf_rs, dkf_rs = Generation_kf_dkf_reciprocal_space.marching_cubes_noBZ_considerations(cif_file,dispersion,mu)
    c = 6.1828814861553365
    kf_fs, dkf_fs = Generation_kf_dkf_fractional_space.marching_cubes_fractional_space(cif_file,dispersion,mu,translate=False)

    vf_rs = Generation_Fermi_velocity.velocity(kf_rs)
    vf_fs = Generation_Fermi_velocity.velocity(kf_fs)

    sigma_rs = Conductivity_from_fractional_space.conductivity(kf_rs,dkf_rs,vf_rs,tau)
    sigma_fs = Conductivity_from_fractional_space.conductivity(kf_fs,dkf_fs,vf_fs,tau)

    n_drude_rs = sigma_rs[0,0]*m_e/e**2
    n_drude_fs = sigma_fs[0,0]*m_e/e**2 
    
    print("kf from rec space : ", kf_rs, "\n average of : ", np.mean(np.linalg.norm(kf_rs,axis = 1)))
    print("kf from frac space : ", kf_fs, "\n average of : ", np.mean(np.linalg.norm(kf_fs,axis = 1)))

    n_disp_rs = np.mean(np.linalg.norm(kf_rs,axis = 1))**2/(2*np.pi*c) * 1e30 #pass to m^-3
    n_disp_fs = np.mean(np.linalg.norm(kf_fs,axis = 1))**2/(2*np.pi*c) * 1e30 #pass to m^-3

    return n_drude_rs, n_disp_rs, n_drude_fs, n_disp_fs


# mu = np.linspace(-1200,1800,30)
# n_drude_rs  = []
# n_drude_fs  = []
# n_disp_rs = []
# n_disp_fs = []

# for m in mu:
#     a, b, c, d = generate_density_comparison(NCCO_dispersion,m)
#     n_drude_rs  += [a]
#     n_disp_rs += [b]
#     n_drude_fs += [c]
#     n_disp_fs  += [d]

# fig, ax = plt.subplots(2,1, figsize = (6,5))

# ax[0].plot(mu,n_drude_rs,c ='b',marker = 'o',ls = '-',lw = 2,label = r"$n_{Drude}$")
# # ax[0].plot(mu,np.ones_like(mu)*m_e/(np.pi*c*hbar**2),ls='--')
# # ax[0].plot(mu,n_disp_rs,c = 'r',marker = 'o',ls = '-',lw = 2,label = r"$n_{disp. rel.}$")

# ax[1].plot(mu,n_drude_fs,c ='b',marker = 'D',ls = '-',lw = 2,label = r"$n_{Drude}$")
# # ax[1].plot(mu,n_disp_fs,c = 'r',marker = 'D',ls = '-',lw = 2,label = r"$n_{disp. rel.}$")

# ax[1].set_xlabel(r"$\mu$")
# ax[1].set_ylabel('Reciprocal space')
# ax[0].set_ylabel('Fractional space')
# ax[0].set_yscale('log')
# ax[1].set_yscale('log')
# ax[0].grid()
# ax[1].grid()
# fig.legend(loc='upper left')

# plt.show()


print(m_e/(np.pi*c*1e-10*hbar**2)*e) ## Supposed slope of the linear dependence for n vs mu (in 1/eVm^-3)