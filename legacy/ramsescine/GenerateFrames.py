"""

GENERATE FRAMES FOR RAMSES MOVIES

This script takes the map frames for a given simulation and converts them into pngs.

By: Curro Rodriguez Montero (currodri@gmail.com)

"""
# Import libraries
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'

import matplotlib
import matplotlib.pyplot as plt
import sys
import argparse
from MovieUtils import *
import multiprocessing
import tqdm
import matplotlib.font_manager as fm
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
from scipy import signal
import numpy as np
from matplotlib.colors import LogNorm
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
from plot_settings import default_clean_names,default_plotting_dictionary
plt.rcParams["axes.axisbelow"] = False

# Functions

Mpc = 3.08567758149137e+24 # Mpc in cm
pc = 3.08567758149137e+18 # pc in cm

def basic_rgb(maps):
    if len(maps) == 3:
        b = maps[0]
        r = maps[1]
        g = maps[2]
    elif len(maps) == 2:
        b = maps[0]
        r = maps[1]
        g = maps[0] * 0.0
    else:
        b = maps[0]
        r = maps[0] * 0.0
        g = maps[0] * 0.0
    nx = maps[0].shape[0]
    ny = maps[0].shape[1]
    rgbArray = np.zeros((nx,ny,3), 'uint8')
    rgbArray[:,:,0] = r*255*0.8
    rgbArray[:,:,1] = g*255*0.8
    rgbArray[:,:,2] = b*255*0.8
    return rgbArray

def get_scalebar(ax, lfac):
    lfac_pc = lfac/(3.08567758149137e+18)
    fontprops = fm.FontProperties(size=16)
    max_size = 0.3 * lfac_pc
    min_size = 0.2 * lfac_pc
    bar_size = 10000 # pc
    unit_name = 'pc'
    bar_size_name = '500'
    iter = 0
    while not min_size <= bar_size <= max_size:
        if bar_size < min_size:
            bar_size = bar_size * 2
        elif bar_size > max_size:
            bar_size = bar_size * 0.5
        iter += 1
        print(iter)
    if 1000 > bar_size/1000 > 1:
        unit_name = 'kpc'
        bar_size_name = str(int(bar_size/1e+3))
    elif bar_size/1000 > 1000:
        unit_name = 'Mpc'
        bar_size_name = str(int(bar_size/1e+6))
    print(bar_size, unit_name, bar_size_name)
    # print(bar_size)
    scalebar = AnchoredSizeBar(ax.transData,
                                bar_size, '%s %s' % (bar_size_name, unit_name), 'lower right', 
                                pad=0.5,
                                color='white',
                                frameon=False,
                                size_vertical=lfac_pc*0.001,
                                sep= 5,
                                fontproperties=fontprops)
            
    return scalebar
def get_scalebar_2(ax, lfac, aexp, dx,fontsize=18):
    window_physical = dx*lfac
    bar_size = window_physical * 0.1
    bar_size = bar_size/pc
    unit_name = 'pc'
    bar_size_name = str(int(bar_size))

    if 1000 > bar_size/1000 > 1:
        unit_name = 'kpc'
        bar_size_name = str(int(bar_size/1e+3))
    elif bar_size/1000 > 1000:
        unit_name = 'Mpc'
        bar_size_name = str(int(bar_size/1e+6))
    fontprops = fm.FontProperties(size=fontsize)
    scalebar = AnchoredSizeBar(ax.transData,
                                bar_size, '%s %s' % (bar_size_name, unit_name), 'lower left', 
                                pad=0.5,
                                color='white',
                                frameon=False,
                                size_vertical=0.1*bar_size,
                                sep= 5,
                                fontproperties=fontprops)
    return scalebar

def init_frame(itype,nvar,nmodel=1):
    plt.style.use('dark_background')
    if itype == 'basic':
        fig, ax = plt.subplots(1, 1, num=None, figsize=(8.,8.), dpi=80, facecolor='k', edgecolor='k')
    elif itype == 'single':
        fig, ax = plt.subplots(1, 1, num=None, figsize=(8.,8.), dpi=80, facecolor='k', edgecolor='k')
    elif itype == 'landscape':
        fig, ax = plt.subplots(1, 1, num=None, figsize=(16.,9.), dpi=100, facecolor='k', edgecolor='k')
    elif itype == 'grid':
        ncol = int(nvar/2)
        figsize = plt.figaspect(float(5 * 2) / float(5 * ncol))
        fig = plt.figure(figsize=figsize, facecolor='k', edgecolor='k')
        plot_grid = fig.add_gridspec(2, ncol, wspace=0, hspace=0,left=0,right=1, bottom=0, top=1)
        ax = []
        for i in range(0,2):
            ax.append([])
            for j in range(0,ncol):
                ax[i].append(fig.add_subplot(plot_grid[i,j]))
        ax = np.asarray(ax)
    elif itype == 'compare':
        ncol = nvar
        nrow = nmodel
        figsize = plt.figaspect(float(10 * nrow) / float(10 * ncol))
        fig = plt.figure(figsize=figsize, facecolor='k', edgecolor='k')
        plot_grid = fig.add_gridspec(nrow, ncol, wspace=0, hspace=0,left=0,right=1, bottom=0, top=1)
        ax = []
        for i in range(0,nrow):
            ax.append([])
            for j in range(0,ncol):
                ax[i].append(fig.add_subplot(plot_grid[i,j]))
        ax = np.asarray(ax)
    return fig,ax

def generate_frame_rgb(args_all):

    # Unpack arguments
    args, snapID, fig, ax = args_all
    moviefolder, clean_plot, variable, proj_axis, limit_key = args.folder, args.clean, args.variables

    # Get units and redshift of selected frame
    lfac, dfac, tfac, aexp = read_infofile(os.path.join(moviefolder, 'info_'+snapID+'.txt'))
    maps = []

    # Custom limits
    limits={'dens':[1e-27,5e-23],'temp':[8e+4,2e+7],'pcrs':[1e-16,5e-8],'var6':[5e-2,1],'stars':[1e+6,1e+9],'dm':[1e+9,1e+12]}

    # Loop over the variables to include in frame
    for namevar in vars:
        convFac = generate_convFac(lfac, dfac, tfac, namevar)
        mappath = os.path.join(moviefolder, namevar+'_'+snapID+'.map')
        pf, ds, ns, aexp_2 = readmap_from_file(mappath, convFac)
        # print(namevar,pf.min(),pf.max())
        pf[pf < limits[namevar][0]] = limits[namevar][0]
        pf[pf > limits[namevar][1]] = limits[namevar][1]
        pf = (np.log10(pf)-np.log10(limits[namevar][0]*0.99))/(np.log10(limits[namevar][1]) - np.log10(limits[namevar][0]*0.99))
        if namevar == 'stars' or namevar == 'dm':
            # PSF convolution for particles
            kernel = np.outer(signal.windows.gaussian(100,1),signal.windows.gaussian(100,1))
            pf = signal.fftconvolve(pf, kernel, mode='same')
        maps.append(pf)
    rgbArray = basic_rgb(maps)
    # plt.style.use('dark_background')
    # fig, ax = plt.subplots(1, 1, num=None, figsize=(8.,8.), dpi=80, facecolor='k', edgecolor='w')
    xlength = ds[0] * lfac / pc
    ylength = ds[1] * lfac / pc
    # print(xlength)
    # print(aexp, aexp_2)
    ex = [-0.5*xlength, 0.5*xlength, -0.5*ylength, 0.5*ylength]
    ax.set_xlim([-0.5*xlength,0.5*xlength])
    ax.set_ylim([-0.5*ylength,0.5*ylength])
    ax.imshow(rgbArray, origin='upper', interpolation='nearest', extent=ex)
    if not clean_plot:
        redshift = 1./aexp - 1.
        ax.text(0.82, 0.95, r'$z = ${z:.2f}'.format(z=redshift), # Redshift
                verticalalignment='bottom', horizontalalignment='left',
                transform=ax.transAxes,
                color='white', fontsize=22)
        scalebar = get_scalebar_2(ax, lfac, aexp, ds[0])
        ax.add_artist(scalebar)
    ax.axis('off')
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
    fig.savefig(os.path.join(moviefolder,'comb_'+snapID+'.png'), format='png', dpi=100)
    ax.clear()

def generate_frame_singlevar(args_all):
    # Unpack arguments
    args, snapID, fig, ax, limit_key = args_all
    moviefolder, clean_plot, variable, proj_axis = args.folder, args.clean, args.variables, args.proj_axis

    if os.path.isfile(os.path.join(moviefolder,'comb_'+snapID+'.png')):
        return

    # Get units and redshift of selected frame
    cosmo, lfac, dfac, tfac, aexp, ctime = read_infofile(os.path.join(moviefolder, 'info_'+snapID+'.txt'))

    namevar = variable[0]
    namevar_orig = namevar
    if namevar == 'var6' or namevar == 'var10':
        namevar = 'metallicity'
    namevar = general_clean_names[variable[0]]
    pltset = general_plotting_dictionary[namevar]
    convFac = generate_convFac(lfac, dfac, tfac, pltset['code_units'])
    mappath = os.path.join(moviefolder, variable[0]+'_'+snapID+'.map')
    pf, ds, ns, aexp_2 = readmap_from_file(mappath, convFac)
    pf[pf < pltset['vmin'+limit_key]] = pltset['vmin'+limit_key]
    pf[pf > pltset['vmax'+limit_key]] = pltset['vmax'+limit_key]
    if namevar == 'stars' or namevar == 'dm':
        # PSF convolution for particles
        kernel = np.outer(signal.windows.gaussian(100,1),signal.windows.gaussian(100,1))
        pf = signal.fftconvolve(pf, kernel, mode='same')
    
    xlength = ds[0] * lfac / pc
    ylength = ds[1] * lfac / pc
    ex = [-0.5*xlength, 0.5*xlength, -0.5*ylength, 0.5*ylength]
    ax.set_xlim([-0.5*xlength,0.5*xlength])
    ax.set_ylim([-0.5*ylength,0.5*ylength])
    ax.axes.xaxis.set_visible(False)
    ax.axes.yaxis.set_visible(False)
    ax.axis('off')

    plot = ax.imshow(np.log10(pf), cmap=pltset['cmap'],vmin=np.log10(pltset['vmin'+limit_key]),
                            vmax=np.log10(pltset['vmax'+limit_key]),origin='upper',extent=ex)

    cbaxes = inset_axes(ax, width="80%", height="4%", loc='upper center')
    cbar = fig.colorbar(plot, cax=cbaxes, orientation='horizontal')
    cbar.set_label(pltset['label'], fontsize=20)#,labelpad=-20, y=0.85)
    cbar.ax.xaxis.label.set_font_properties(matplotlib.font_manager.FontProperties(weight='bold',size=20))
    cbar.ax.tick_params(axis='x', pad=-14, labelsize=15,labelcolor='white')
    cbar.ax.tick_params(size=0)

    if cosmo:
        redshift = 1./aexp - 1.
        ax.text(0.70, 0.05, r'$z = ${z:.2f}'.format(z=redshift), # Redshift
                    verticalalignment='bottom', horizontalalignment='left',
                    transform=ax.transAxes,
                    color='white', fontsize=10,fontweight='bold')
    else:
        ctime = ctime * tfac / 3.15576e+13
        ax.text(0.5, 0.05, r'$t = ${z:.1f} Myr'.format(z=ctime), # Time in Myr
                    verticalalignment='bottom', horizontalalignment='left',
                    transform=ax.transAxes,
                    color='white', fontsize=10,fontweight='bold')
    
    scalebar = get_scalebar_2(ax, lfac, aexp, ds[0])
    ax.add_artist(scalebar)

    fig.subplots_adjust(hspace=0,wspace=0,left=0,right=1, bottom=0, top=1)
    fig.savefig(os.path.join(moviefolder,'comb_'+snapID+'.png'), format='png', dpi=200)
    ax.clear()

    return

def save_figure_divisible_by_two(fig, filepath, dpi=200):
    """
    Save a Matplotlib figure ensuring the width and height in pixels are divisible by 2.

    Args:
        fig (matplotlib.figure.Figure): The figure to save.
        filepath (str): Path to save the figure.
        dpi (int): Dots per inch for the saved figure.
    """
    # Get the current figure size in inches
    width_in, height_in = fig.get_size_inches()
    
    # Calculate the pixel dimensions
    width_px = int(width_in * dpi)
    height_px = int(height_in * dpi)
    
    # Adjust dimensions to ensure divisibility by 2
    if width_px % 2 != 0:
        width_px += 1
    if height_px % 2 != 0:
        height_px += 1
    
    # Update the figure size to match the new pixel dimensions
    fig.set_size_inches(width_px / dpi, height_px / dpi)
    
    # Save the figure
    fig.savefig(filepath, format='png', dpi=dpi)

def generate_frame_grid(args_all):

    # Unpack arguments
    args, snapID, fig, ax,limit_key = args_all
    moviefolder, clean_plot, variables, proj_axis = args.folder, args.clean, args.variables, args.proj_axis

    if os.path.isfile(os.path.join(moviefolder,'comb_'+snapID+'.png')):
        return

    # Get units and redshift of selected frame
    cosmo, lfac, dfac, tfac, aexp, ctime = read_infofile(os.path.join(moviefolder, 'info_'+snapID+'.txt'))
    maps = []

    # Loop over subplots
    for i in range(0, ax.shape[0]):
        for j in range(0, ax.shape[1]):
            ivar = i*ax.shape[1] + j
            if ivar >= len(variables) :
                # Clear that extra panel
                ax[i,j].get_xaxis().set_visible(False)
                ax[i,j].get_yaxis().set_visible(False)
                break
            namevar = variables[ivar]
            namevar_orig = namevar
            if namevar == 'var6' or namevar == 'var10':
                namevar = 'metallicity'
            namevar = general_clean_names[variables[ivar]]
            pltset = general_plotting_dictionary[namevar]
            convFac = generate_convFac(lfac, dfac, tfac, pltset['code_units'])
            mappath = os.path.join(moviefolder, variables[ivar]+'_'+snapID+'.map')
            pf, ds, ns, aexp_2 = readmap_from_file(mappath, convFac)
            # print(namevar, convFac, pf.min(),pf.max())
            pf[pf < pltset['vmin'+limit_key]] = pltset['vmin'+limit_key]
            pf[pf > pltset['vmax'+limit_key]] = pltset['vmax'+limit_key]
            if namevar == 'stars' or namevar == 'dm':
                # PSF convolution for particles
                kernel = np.outer(signal.windows.gaussian(100,1),signal.windows.gaussian(100,1))
                pf = signal.fftconvolve(pf, kernel, mode='same')
            
            xlength = ds[0] * lfac / pc
            ylength = ds[1] * lfac / pc
            ex = [-0.5*xlength, 0.5*xlength, -0.5*ylength, 0.5*ylength]
            ax[i,j].set_xlim([-0.5*xlength,0.5*xlength])
            ax[i,j].set_ylim([-0.5*ylength,0.5*ylength])
            ax[i,j].axes.xaxis.set_visible(False)
            ax[i,j].axes.yaxis.set_visible(False)
            ax[i,j].axis('off')

            if pltset['logscale']==False:
                plot = ax[i,j].imshow(pf, cmap=pltset['cmap'],vmin=pltset['vmin'+limit_key],
                                    vmax=pltset['vmax'+limit_key],origin='upper',extent=ex)
            else:
                plot = ax[i,j].imshow(np.log10(pf), cmap=pltset['cmap'],vmin=np.log10(pltset['vmin'+limit_key]),
                                    vmax=np.log10(pltset['vmax'+limit_key]),origin='upper',extent=ex)
            
            cbaxes = inset_axes(ax[i,j], width="80%", height="5%", loc='upper center')
            cbar = fig.colorbar(plot, cax=cbaxes, orientation='horizontal')
            if pltset['logscale']==False:
                cbar.set_label(pltset['label'],color='white',fontsize=8)
            else:
                cbar.set_label(pltset['label_log '],color='white',fontsize=8)
            cbar.ax.tick_params(axis='x', pad=-6.5, labelsize=8,labelcolor='white')
            cbar.ax.tick_params(axis='x',which='both',length=0,width=0)
            cbar.ax.tick_params(length=0,width=0)
            cbar.outline.set_linewidth(1)
            cbar.ax.set_axisbelow(False)

            if i==ax.shape[0]-1 and j==ax.shape[1]-1:
                if cosmo:
                    redshift = 1./aexp - 1.
                    ax[i,j].text(0.70, 0.05, r'$z = ${z:.2f}'.format(z=redshift), # Redshift
                                verticalalignment='bottom', horizontalalignment='left',
                                transform=ax[i,j].transAxes,
                                color='white', fontsize=10,fontweight='bold')
                else:
                    ctime = ctime * tfac / 3.15576e+13
                    ax[i,j].text(0.5, 0.05, r'$t = ${z:.1f} Myr'.format(z=ctime), # Time in Myr
                                verticalalignment='bottom', horizontalalignment='left',
                                transform=ax[i,j].transAxes,
                                color='white', fontsize=10,fontweight='bold')

    fig.subplots_adjust(hspace=0,wspace=0,left=0,right=1, bottom=0, top=1)
    save_figure_divisible_by_two(fig, os.path.join(moviefolder,'comb_'+snapID+'.png'), dpi=200)
    for i in range(0, ax.shape[0]):
        for j in range(0, ax.shape[1]):
            ax[i,j].clear()

    return
def generate_grid_compare(args_all):

    # Unpack arguments
    args, snapID, fig, ax, limit_key, sec_aexp, sec_snapids = args_all
    models, moviefolder, clean_plot, variables, proj_axis = args.model, args.folder, args.clean, \
                                                             args.variables, args.proj_axis

    tempfolder = os.path.join(os.getcwd(),'temp_'+moviefolder)
    if os.path.isfile(os.path.join(tempfolder,'comb_'+snapID+'.png')):
        return

    # Loop over models
    main_aexp = 0.0
    main_ID = 0
    for i in range(0, ax.shape[0]):

        mfolder = os.path.join(os.getcwd(),models[i],moviefolder)

        if i==0:
            # Get units and redshift of selected frame
            cosmo, lfac, dfac, tfac, aexp, ctime = read_infofile(os.path.join(mfolder, 'info_'+snapID+'.txt'))
            main_aexp = ctime
            main_ID = snapID
        else:
            # Find the closest frame to the main in the secondary model
            diff = abs(sec_aexp[i-1] - main_aexp)
            snapID = sec_snapids[i-1][np.argmin(diff)]
            cosmo, lfac, dfac, tfac, aexp, ctime = read_infofile(os.path.join(mfolder, 'info_'+snapID+'.txt'))
        
        # Loop over variables
        for j in range(0, ax.shape[1]):
            ivar = j
            namevar = variables[ivar]
            namevar_orig = namevar
            if namevar == 'var6' or namevar == 'var10':
                namevar = 'metallicity'
            namevar = general_clean_names[variables[ivar]]
            pltset = general_plotting_dictionary[namevar]
            convFac = generate_convFac(lfac, dfac, tfac, pltset['code_units'])
            mappath = os.path.join(mfolder, variables[ivar]+'_'+snapID+'.map')
            pf, ds, ns, aexp_2 = readmap_from_file(mappath, convFac)
            # print(namevar, pf.min(),pf.max())
            pf[pf < pltset['vmin'+limit_key]] = pltset['vmin'+limit_key]
            pf[pf > pltset['vmax'+limit_key]] = pltset['vmax'+limit_key]
            if namevar == 'stars' or namevar == 'dm':
                # PSF convolution for particles
                kernel = np.outer(signal.windows.gaussian(100,1),signal.windows.gaussian(100,1))
                pf = signal.fftconvolve(pf, kernel, mode='same')
            
            xlength = ds[0] * lfac / pc
            ylength = ds[1] * lfac / pc
            ex = [-0.5*xlength, 0.5*xlength, -0.5*ylength, 0.5*ylength]
            ax[i,j].set_xlim([-0.5*xlength,0.5*xlength])
            ax[i,j].set_ylim([-0.5*ylength,0.5*ylength])
            ax[i,j].axes.xaxis.set_visible(False)
            ax[i,j].axes.yaxis.set_visible(False)
            ax[i,j].axis('off')

            plot = ax[i,j].imshow(np.log10(pf), cmap=pltset['cmap'],vmin=np.log10(pltset['vmin'+limit_key]),
                                    vmax=np.log10(pltset['vmax'+limit_key]),origin='upper',extent=ex)
            if i == 0:
                cbaxes = inset_axes(ax[i,j], width="80%", height="5%", loc='upper center')
                cbar = fig.colorbar(plot, cax=cbaxes, orientation='horizontal')
                cbar.set_label(pltset['label'],color='white',fontsize=8)
                cbar.ax.tick_params(axis='x', pad=-6.5, labelsize=8,labelcolor='white')
                cbar.ax.tick_params(axis='x',which='both',length=0,width=0)
                cbar.ax.tick_params(length=0,width=0)
                cbar.outline.set_linewidth(1)
                cbar.ax.set_axisbelow(False)

            if i==ax.shape[0]-1 and j==ax.shape[1]-1:
                if cosmo:
                    redshift = 1./aexp - 1.
                    ax[i,j].text(0.65, 0.05, r'$z = ${z:.2f}'.format(z=redshift), # Redshift
                                verticalalignment='bottom', horizontalalignment='left',
                                transform=ax[i,j].transAxes,
                                color='white', fontsize=7,fontweight='bold')
                else:
                    ctime = ctime * tfac / 3.15576e+13
                    ax[i,j].text(0.5, 0.05, r'$t = ${z:.1f} Myr'.format(z=ctime), # Time in Myr
                                verticalalignment='bottom', horizontalalignment='left',
                                transform=ax[i,j].transAxes,
                                color='white', fontsize=10,fontweight='bold')
            if j==ax.shape[1]-1:
                if cosmo:
                    scalebar = get_scalebar_2(ax[i,j], lfac, aexp, ds[0], fontsize=7)
                    ax[i,j].add_artist(scalebar)
                else:
                    scalebar = get_scalebar_2(ax[i,j], lfac, ctime, ds[0], fontsize=7)
                    ax[i,j].add_artist(scalebar)
            if j == 0:
                if user_env:
                    print_name = sim_names[models[i]]
                else:
                    print_name = models[i]
                    
                ax[i,j].text(0.05, 0.05, print_name, # Sim name
                            verticalalignment='bottom', horizontalalignment='left',
                            transform=ax[i,j].transAxes,
                            color='white', fontsize=5,fontweight='bold')

    fig.subplots_adjust(hspace=0,wspace=0,left=0,right=1, bottom=0, top=1)
    fig.savefig(os.path.join(tempfolder,'comb_'+main_ID+'.png'), format='png', dpi=300)
    for i in range(0, ax.shape[0]):
        for j in range(0, ax.shape[1]):
            ax[i,j].clear()

    return


# Parse the command line argument.
parser = argparse.ArgumentParser(description='Create PNGs for the given movie folder:')
parser.add_argument('variables', metavar="S", type=str, nargs="+", default='all', help="List of variables to include in plot (max 3).")
parser.add_argument('--folder', metavar="F", type=str, default='./', help="Folder where the simulation saved the movie maps.")
parser.add_argument('--itype', metavar="IT", type=str, default='basic', help="Image type.")
parser.add_argument('--proj_axis', metavar="IT", type=str, default='z', help="Projection axis of movie frames.")
parser.add_argument('--lim',metavar="L",type=str,default='galaxy',help='What preset limits for colormaps to use.')
parser.add_argument('--model',metavar="M",type=str,default='', nargs="+",help='For the comparison movie, what models to use.')
parser.add_argument('--clean', action='store_true', help='Make plot without scale bar and time/redshift.')
args = parser.parse_args()

# Check for a environment file
dictionaries_path = os.path.join(os.getcwd(), 'my_settings.py')

# Check if dictionaries.py exists
if os.path.isfile(dictionaries_path):
    sys.path.append(os.getcwd())
    import my_settings as user_dictionaries

    # Use the dictionaries from the file
    user_env = True
    sim_names = user_dictionaries.sim_names
    general_clean_names = user_dictionaries.clean_names
    general_plotting_dictionary = user_dictionaries.plotting_dictionary
    print('I found your personal movie settings! Using them to create the movie.')
else:
    # Use default dictionaries
    user_env = False
    general_clean_names = default_clean_names
    general_plotting_dictionary = default_plotting_dictionary


print('Initialising frame...')
# Create Figure
fig, ax = init_frame(args.itype,len(args.variables),nmodel=len(args.model))

#Let's create a pool of workers, that is a set of processes that we can use to handle computation.
if args.itype == 'compare':
    num_proc = multiprocessing.cpu_count()
    print('Using %s processors for this movie.'%num_proc)
    p_workers = multiprocessing.Pool(num_proc,maxtasksperchild=30)
    folderpath = os.path.join(os.getcwd(), args.model[0], args.folder)
    files = filter(lambda file:file[-3:] == 'txt' and file[:4] == 'info', os.listdir(folderpath))
    snapIDs = np.array([ID[5:-4] for ID in files])
    if not os.path.exists(os.path.join(os.getcwd(),'temp_'+args.folder)):
        os.mkdir(os.path.join(os.getcwd(),'temp_'+args.folder))
    # Get all expansion factors for secondary models
    print('Preparing secondary model arrays…')
    sec_aexp = []
    sec_snapids = []
    for i in range(1, len(args.model)):
        fp = os.path.join(os.getcwd(), args.model[i], args.folder)
        fs = list(filter(lambda file:file[-3:] == 'txt' and file[:4] == 'info', os.listdir(fp)))
        sids = np.array([ID[5:-4] for ID in fs])
        a = np.zeros(len(fs))
        for j,f in enumerate(fs):
            cosmo, lfac, dfac, tfac, aexp, ctime = read_infofile(os.path.join(fp, f))
            a[j] = ctime
        sort_index = np.argsort(a)
        sec_aexp.append(a[sort_index])
        sec_snapids.append(sids[sort_index])

else:
    num_proc = multiprocessing.cpu_count()
    print('Using %s processors for this movie.'%num_proc)
    p_workers = multiprocessing.Pool(num_proc,maxtasksperchild=30)
    files = filter(lambda file:file[-3:] == 'txt' and file[:4] == 'info', os.listdir(args.folder))

    snapIDs = np.array([ID[5:-4] for ID in files])

if args.lim == 'default':
    limit_key = ''
else:
    limit_key = '_'+args.lim

if args.itype == 'basic':
    arg_tuples = [(args, snapIDs[i], fig, ax, limit_key) for i in range(0, len(snapIDs))]
    for _ in tqdm.tqdm(p_workers.imap_unordered(generate_frame_rgb, arg_tuples), total=len(arg_tuples)):
        pass
elif args.itype == 'single' or args.itype == 'landscape':
    arg_tuples = [(args, snapIDs[i], fig, ax, limit_key) for i in range(0, len(snapIDs))]
    for _ in tqdm.tqdm(p_workers.imap_unordered(generate_frame_singlevar, arg_tuples), total=len(arg_tuples)):
        pass
elif args.itype == 'grid':
    arg_tuples = [(args, snapIDs[i], fig, ax, limit_key) for i in range(0, len(snapIDs))]
    for _ in tqdm.tqdm(p_workers.imap_unordered(generate_frame_grid, arg_tuples), total=len(arg_tuples)):
        pass
elif args.itype == 'compare':
    arg_tuples = [(args, snapIDs[i], fig, ax, limit_key, sec_aexp, sec_snapids) for i in range(0, len(snapIDs))]
    for _ in tqdm.tqdm(p_workers.imap_unordered(generate_grid_compare, arg_tuples), total=len(arg_tuples)):
        pass
