"""

GENERATE FRAMES FOR RAMSES MOVIES

This script takes the map frames for a given simulation and converts them into pngs.

By: Curro Rodriguez Montero (currodri@gmail.com)

"""
# Import libraries

import matplotlib
import matplotlib.pyplot as plt
import os
import argparse
from MovieUtils import *
import multiprocessing
import tqdm
import matplotlib.font_manager as fm
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
from scipy import signal
import time
from matplotlib.colors import LogNorm
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import seaborn as sns
sns.set(style="dark")
plt.rc('text', usetex=True)
plt.rc('font', family='serif', weight='bold')
hfont = {'fontname':'Helvetica'}
matplotlib.rc('text', usetex = True)
matplotlib.rc('font', **{'family' : "serif"})
params= {'text.latex.preamble' : [r'\usepackage{amsmath}']}
matplotlib.rcParams.update(params)
plt.rcParams["axes.axisbelow"] = False

# Functions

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
def get_scalebar_2(ax, lfac, comovBox):
    redshift_init = 500
    comovBox = comovBox * (3.08567758149137e+18) * 1e+6
    boxsizes = np.linspace(1/(1+redshift_init),1, 50) * comovBox
    diff = abs(lfac - boxsizes)
    bar_size = boxsizes[np.argmin(diff)] * 0.2
    bar_size = bar_size/(3.08567758149137e+18)
    unit_name = 'pc'
    bar_size_name = '500'

    if 1000 > bar_size/1000 > 1:
        unit_name = 'kpc'
        bar_size_name = str(int(bar_size/1e+3))
    elif bar_size/1000 > 1000:
        unit_name = 'Mpc'
        bar_size_name = str(int(bar_size/1e+6))
    # print(bar_size, unit_name, bar_size_name)
    fontprops = fm.FontProperties(size=16)
    scalebar = AnchoredSizeBar(ax.transData,
                                bar_size, '%s %s' % (bar_size_name, unit_name), 'lower right', 
                                pad=0.5,
                                color='white',
                                frameon=False,
                                size_vertical=(lfac/(3.08567758149137e+18))*0.01,
                                sep= 5,
                                fontproperties=fontprops)
    return scalebar

def init_frame(itype,nvar):
    plt.style.use('dark_background')
    if itype == 'basic':
        fig, ax = plt.subplots(1, 1, num=None, figsize=(8.,8.), dpi=80, facecolor='k', edgecolor='k')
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
    return fig,ax

def generate_frame_rgb(args_all):

    # Unpack arguments
    args, snapID, fig, ax = args_all
    moviefolder, clean_plot, vars = args.folder, args.clean, args.variables

    # Get units and redshift of selected frame
    lfac, dfac, tfac, aexp = read_infofile(os.path.join(moviefolder, 'info_'+snapID+'.txt'))
    maps = []

    # Custom limits
    limits={'dens':[1e-27,5e-23],'temp':[1e+5,1e+8],'pcrs':[1e-16,5e-8],'var6':[5e-4,1],'stars':[1e+6,1e+9]}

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
            kernel = np.outer(signal.gaussian(100,1),signal.gaussian(100,1))
            pf = signal.fftconvolve(pf, kernel, mode='same')
        maps.append(pf)
    rgbArray = basic_rgb(maps)
    # plt.style.use('dark_background')
    # fig, ax = plt.subplots(1, 1, num=None, figsize=(8.,8.), dpi=80, facecolor='k', edgecolor='w')
    xlength = ns[0] * ds[0] * aexp * 1e+6
    ylength = ns[1] * ds[1] * aexp * 1e+6
    # print(xlength)
    # print(aexp, aexp_2)
    # print(xlength, ylength, xlength*aexp, lfac/(3.08567758149137e+24), ds[0], ns[0])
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
        scalebar = get_scalebar_2(ax, lfac, ns[0] * ds[0])
        ax.add_artist(scalebar)
    ax.axis('off')
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
    fig.savefig(os.path.join(moviefolder,'comb_'+snapID+'.png'), format='png', dpi=100)
    ax.clear()

def generate_frame_grid(args_all):

    # Unpack arguments
    args, snapID, fig, ax = args_all
    moviefolder, clean_plot, variables, proj_axis = args.folder, args.clean, args.variables, args.proj_axis

    # Get units and redshift of selected frame
    lfac, dfac, tfac, aexp = read_infofile(os.path.join(moviefolder, 'info_'+snapID+'.txt'))
    maps = []

    # Custom limits
    limits={'dens':[5e-28,5e-23],'temp':[5e+4,4e+6],
            'pcrs':[1e-16,5e-8],'var6':[5e-4,1],
            'stars':[1e+3,1e+7],'dm':[1e+5,1e+7],
            'pmag':[0,1],'v_proj':[55,1000]}
    # Colormaps
    colormaps = {'dens':sns.color_palette("mako", as_cmap=True),
                'temp':sns.color_palette("rocket", as_cmap=True),
                'var6':'viridis',
                'stars':'gray',
                'dm': 'cividis',
                'v_proj':sns.color_palette("coolwarm", as_cmap=True)}
    # Label names
    labelname = {'dens':r'Gas Column Density [$\log M_{\odot}$ kpc$^{-2}$]',
                'temp':r'Temperature [K]',
                'var6':r'Metallicity [$\log Z/Z_{\odot}$]',
                'stars':r'Stellar Column Density [$\log M_{\odot}$ kpc$^{-2}$]',
                'dm':r'DM Column Density [$\log M_{\odot}$ kpc$^{-2}$]',
                'v_proj':r'Projected gas velocity [km/s]'}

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
            if namevar == 'v_proj':
                if proj_axis == 'z':
                    u = 'vx'
                    v = 'vy'
                elif proj_axis == 'y':
                    u = 'vx'
                    v = 'vz'
                elif proj_axis == 'x':
                    u = 'vy'
                    v = 'vz'
                else:
                    print('The projection axis needs to be x,y or z!')
                    continue
                convFac = generate_convFac(lfac, dfac, tfac, u)
                mappath_u = os.path.join(moviefolder, u+'_'+snapID+'.map')
                pfu, ds, ns, aexp_2 = readmap_from_file(mappath_u, convFac)
                mappath_v = os.path.join(moviefolder, v+'_'+snapID+'.map')
                convFac = generate_convFac(lfac, dfac, tfac, v)
                # pfv, ds, ns, aexp_2 = readmap_from_file(mappath_v, convFac)
                pf = pfu#np.sqrt(pfu**2 + pfv**2)
            else:
                convFac = generate_convFac(lfac, dfac, tfac, namevar)
                mappath = os.path.join(moviefolder, namevar+'_'+snapID+'.map')
                pf, ds, ns, aexp_2 = readmap_from_file(mappath, convFac)
            pf[pf < limits[namevar][0]] = limits[namevar][0]
            pf[pf > limits[namevar][1]] = limits[namevar][1]
            if namevar == 'stars' or namevar == 'dm':
                # PSF convolution for particles
                kernel = np.outer(signal.gaussian(100,1),signal.gaussian(100,1))
                pf = signal.fftconvolve(pf, kernel, mode='same')
            
            xlength = ns[0] * ds[0] * aexp * 1e+6
            ylength = ns[1] * ds[1] * aexp * 1e+6
            ex = [-0.5*xlength, 0.5*xlength, -0.5*ylength, 0.5*ylength]
            ax[i,j].set_xlim([-0.5*xlength,0.5*xlength])
            ax[i,j].set_ylim([-0.5*ylength,0.5*ylength])
            ax[i,j].axes.xaxis.set_visible(False)
            ax[i,j].axes.yaxis.set_visible(False)
            ax[i,j].axis('off')

            if namevar != 'v_proj':
                plot = ax[i,j].imshow(np.log10(pf), cmap=colormaps[namevar],origin='upper',extent=ex)
            else:
                plot = ax[i,j].imshow(pf, cmap=colormaps[namevar],origin='upper',extent=ex)

            cbaxes = inset_axes(ax[i,j], width="80%", height="5%", loc='lower center')
            cbar = fig.colorbar(plot, cax=cbaxes, orientation='horizontal')
            cbar.set_label(labelname[namevar], fontsize=8,labelpad=-20, y=0.85)
            cbar.ax.xaxis.label.set_font_properties(matplotlib.font_manager.FontProperties(weight='bold',size=8))
            cbar.ax.tick_params(axis='x', pad=-6, labelsize=6,labelcolor='white')
            cbar.ax.tick_params(size=0)

    fig.subplots_adjust(hspace=0,wspace=0,left=0,right=1, bottom=0, top=1)
    fig.savefig(os.path.join(moviefolder,'comb_'+snapID+'.png'), format='png', dpi=200)
    for i in range(0, ax.shape[0]):
        for j in range(0, ax.shape[1]):
            ax[i,j].clear()


if __name__ == '__main__':
    # Parse the command line argument.
    parser = argparse.ArgumentParser(description='Create PNGs for the given movie folder:')
    parser.add_argument('variables', metavar="S", type=str, nargs="+", default='all', help="List of variables to include in plot (max 3).")
    parser.add_argument('--folder', metavar="F", type=str, default='./', help="Folder where the simulation saved the movie maps.")
    parser.add_argument('--itype', metavar="IT", type=str, default='basic', help="Image type.")
    parser.add_argument('--proj_axis', metavar="IT", type=str, default='z', help="Projection axis of movie frames.")
    parser.add_argument('--clean', action='store_true', help='Make plot without scale bar and time/redshift.')
    parser.add_argument('--np', metavar="NP", type=int, default=1, help="Number of cores for multiprocessing.")
    args = parser.parse_args()
    
    # Create Figure
    fig, ax = init_frame(args.itype,len(args.variables))

    #Let's create a pool of workers, that is a set of processes that we can use to handle computation.
    num_proc = args.np
    p_workers = multiprocessing.Pool(num_proc)
    files = filter(lambda file:file[-3:] == 'txt', os.listdir(args.folder))

    snapIDs = np.array([ID[5:-4] for ID in files])

    arg_tuples = [(args, snapIDs[i], fig, ax) for i in range(0, len(snapIDs))]

    if args.itype == 'basic':
        for _ in tqdm.tqdm(p_workers.imap_unordered(generate_frame_rgb, arg_tuples), total=len(arg_tuples)):
            pass
    elif args.itype == 'grid':
        for _ in tqdm.tqdm(p_workers.imap_unordered(generate_frame_grid, arg_tuples), total=len(arg_tuples)):
            pass
    


