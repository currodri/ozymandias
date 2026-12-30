import matplotlib.pyplot as plt
import json
import swiftascmaps
import seaborn as sns
sns.set_theme(style="white")

default_clean_names = {'dens':'density','temp':'temperature','var6':'metallicity',
                       'pmag':'magnetic_pressure','pcrs':'cr_pressure','xHII':'xHII',
                       'xHeII':'xHeII','xHeIII':'xHeIII','stars':'stars','dm':'dm'}

default_plotting_dictionary = dict(
    density = {'cmap': sns.color_palette("mako", as_cmap=True),
                'text_over':'white',
                'label':r'Gas Column Density [$\log M_{\odot}$ kpc$^{-2}$]',
                'label_log':r'$\log\left(\frac{\rho}{{\rm g cm}^{-3}}\right)$',
                'units':'g*cm**-3',
                'vmin':5e-28,
                'vmax':5e-23,
                'vmin_galaxy':2e-28,
                'vmax_galaxy':5e-22,
                'code_units':'code_density'
    },
    temperature = {'cmap':sns.color_palette("rocket", as_cmap=True),
                'text_over':'white',
                'label':r'Temperature [$\log{\rm K}$]',
                'label_log':r'$\log\left(\frac{T}{{\rm K}}\right)$',
                'units':'K',
                'vmin':5e+2,
                'vmax':2e+6,
                'vmin_galaxy':8e+2,
                'vmax_galaxy':8e+6,
                'code_units':'code_temperature'
    },
    metallicity = {'cmap':'swift.nineteen_eighty_nine',
                    'text_over':'black',
                    'label':r'Metallicity [$\log Z/Z_{\odot}$]',
                    'label_log':r'$\log\left(Z/Z_{\odot}\right)$',
                    'units':'dimensionless',
                    'vmin':5e-4,
                    'vmax':1.5,
                    'vmin_galaxy':5e-3,
                    'vmax_galaxy':1.5,
                    'code_units':'code_metallicity'
    },
    magnetic_pressure = {'cmap':sns.cubehelix_palette(reverse=True,as_cmap=True),
                                'text_over':'white',
                                'label':r'Magnetic energy density [erg/cm$^{3}$]',
                                'label_log':r'$\log(\frac{\varepsilon_{\rm mag}}{{\rm erg/cm}^{3}})$',
                                'units':'erg*cm**-3',
                                'vmin':5e-17,
                                'vmax':3e-12,
                                'vmin_galaxy':4e-17,
                                'vmax_galaxy':5e-11

    },
    cr_pressure = {'cmap':'YlGnBu_r',#sns.cubehelix_palette(start=2, rot=0, dark=0, light=.95, reverse=False, as_cmap=True),
                        'text_over':'black',
                        'label':r'CR energy density [erg/cm$^{3}$]',
                        'label_log':r'$\log(\frac{\varepsilon_{\rm CR}}{{\rm erg/cm}^{3}})$',
                        'units':'erg*cm**-3',
                        'vmin':7e-18,
                        'vmax':8e-11,
                        'vmin_galaxy':6e-14,
                        'vmax_galaxy':2e-10

    },
    xHII = {'cmap':'bone',
            'text_over':'white',
            'label':r'Hydrogen I ionisation fraction',
            'label_log':r'$\log(X_{\rm HII})$',
            'units':'dimensionless',
            'vmin':5e-4,
            'vmax':0.8,
            'vmin_galaxy':5e-4,
            'vmax_galaxy':0.8

    },
    xHeII = {'cmap':'swift.red',
            'text_over':'white',
            'label':r'Helium II ionisation fraction',
            'label_log':r'$\log(X_{\rm HeII})$',
            'units':'dimensionless',
            'vmin':5e-4,
            'vmax':0.8,
            'vmin_galaxy':5e-4,
            'vmax_galaxy':0.8

    },
    xHeIII = {'cmap':'swift.red',
                'text_over':'white',
                'label':r'Helium III ionisation fraction',
                'label_log':r'$\log(X_{\rm HeIII})$',
                'units':'dimensionless',
                'vmin':5e-4,
                'vmax':0.8

    },

    stars = {'cmap':'gray',
                'text_over':'white',
                'label':r'Projected stellar mass [$\log M_{\odot}$]',
                'label_log':r'$\log\left(\frac{M_{*}}{{\rmM}_{\odot}}\right)$',
                'units':'Msun',
                'vmin':8e+2,
                'vmax':3e+7,
                'vmin_galaxy':8e+2,
                'vmax_galaxy':3e+7,
                'code_units':'code_mass'
    },
    dm = {'cmap':'bone',
                        'text_over':'white',
                        'label':r'DM Column Density [$\log M_{\odot}$ kpc$^{-2}$]',
                        'label_log':r'$\log\left(\frac{\Sigma_{\rm DM}}{{\rmM}_{\odot}{\rm kpc}^{-2}}\right)$',
                        'units':'Msun/(kpc**2)',
                        'vmin':7e+4,
                        'vmax':3e+7,
                        'vmin_borg':5e+6,
                        'vmax_borg':7e+9,
                        'vmin_galaxy':4e+7,
                        'vmax_galaxy':3e+9

    }
)