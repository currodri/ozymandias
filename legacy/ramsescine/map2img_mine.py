#! /usr/bin/env python3
import numpy as np
import sys
import os
import matplotlib.pyplot as plt

def readmap_from_file(mappath,convFac):
    '''
    Para leer las imágenes de las movies desde los archivos que genera RAMSES puedes util\
izar
    la siguiente función, a la que le tienes que entregar la localización del mapa en dis\
co
    (map path) y el factor de conversión a unidades físicas (puedes dejarlo como 1 por ah\
ora).
    '''
    with open(mappath,'r') as mapfile:
        ig = np.fromfile(mapfile, dtype=np.int32, count=1)
        time, dx, dy, dz = np.fromfile(mapfile, dtype=np.float64, count=4)
        ig, ig, nx, ny = np.fromfile(mapfile, dtype=np.int32, count=4)
        if (nx != ny): print ("Warning: X-Y dimensions are different")
        nn = nx
        OrgData = np.fromfile(mapfile, dtype=np.float32)
        data = OrgData
        data = data[2:-1]
        shapedata = []
        for i in range(0,nn):
            line = []
            for j in range(0,nn):
                line.append(data[j+(nn-1-i)*nn])
            shapedata.append(line)
        pf = shapedata
        pf = np.array(pf)
        pf = pf * convFac
        ds = [dx, dy, dz]
        ns = [nx, ny]
    return pf, ds, ns


def read_infofile(infopath):
    '''
    Por otro lado, también tienes el siguiente código que lee desde el info file cuales s\
on
    las conversiones físicas del output correspondiente, a la que le tienes que entregar \
la
    localización del info file (infopath)
    '''
    # Open info file and read the conversion factors from it
    print(infopath)                                                                      \

    with open(infopath,'r') as infofile:
        cc = 1
        while (cc < 20):
            newline = infofile.readline()
            linehead = newline[0:11].strip()
            if (linehead == "time")  : ctime = float(newline[13:].strip())
            if (linehead == "unit_l"): lfac  = float(newline[13:].strip())
            if (linehead == "unit_d"): dfac  = float(newline[13:].strip())
            if (linehead == "unit_t"): tfac  = float(newline[13:].strip())
            if (linehead == "boxlen"): boxl  = float(newline[13:].strip())
            cc = cc + 1
    return lfac, dfac, tfac, ctime, boxl

def generate_convFac(lfac,dfac,tfac,ivar):
    '''
    Y finalmente, si quieres convertir a unidades físicas, tendrás que determinar cual es
    la cantidad que tiene el mapa. Yo esto lo hago con la siguiente función, a la
    que le tienes que pasar los factores que ha generado la anterior al leer el info file\
,
    y la identificación de la variable (yo lo llamo ivar). Esta función te devuelve convF\
ac,
    que es el necesario para generar los mapas con las dimensiones físicas correctas
    '''
    # Gas density (g/cc)                                                                 \
                                                                                         \

    if (ivar == 'dens'):
        convFac = dfac
    # Gas temperature (K)                                                                \
                                                                                         \

    elif (ivar == 'temp'):
        convFac = 1.0
    # DM density (g/cc) ! Is this correct?                                               \
                                                                                         \

    elif (ivar == 4):
        convFac = dfac
    # Mag. energy density / mag. pressure (g s^-2 cm^-1)                                 \
                                                                                         \

    elif (ivar == 7):
        convFac = dfac * (lfac/tfac)**2
    # Cosmic rays energy density / CR pressure (g s^-2 cm^-1)                            \
                                                                                         \

    elif (ivar == 'var9'):
        convFac = dfac * (lfac/tfac)**2
    # Magnetic field (sqrt(g/cm) s^-1)                                                   \
                                                                                         \

    elif (ivar in [6,17,18]):
        convFac = dfac * (lfac/tfac)**2
        convFac = convFac**0.5
    # Default factor - code units                                                        \
                                                                                         \

    else:
        print( "Variable not found, maintaining code units")
        convFac = 1.0
    return convFac

def frame_generator(args):
    Myr = 0.3154464e+14 # in s
    pc = 3.0856776e+18 # in cm
    plt.style.use('dark_background')
    frame, path, variables, v = args
    fig, ax = plt.subplots(1, 1, num=None, figsize=(8.,7.), dpi=80, facecolor='k', edgeco\
lor='w')
    lfac, dfac, tfac, ctime, boxl = read_infofile(frame[0])
    bl = 0.5*boxl*lfac/pc
    ex = [-bl,bl,-bl,bl]
    time = ctime
    if time <= 1.0:
        frame_num = frame[0][5:-4]

        data = []

        print('Making frame '+frame_num+' at time '+str(time)+' Myr')
        for k in range(0,len(variables)):
            convFac = generate_convFac(lfac,dfac,tfac,str(variables[k]))
            pf, ds, ns = readmap_from_file(frame[k+1],convFac)
            print(time, variables[k], pf.min(), pf.max())
            pf = np.log10(pf + 10**(v[k][0])*1e-4)
            pf[pf<v[k][0]] = v[k][0]
            pf[pf>v[k][1]] = v[k][1]
            pf = (pf-v[k][0])/(v[k][1]-v[k][0])
            data.append(pf)
        if len(data) == 3:
            r = data[1]
            g = data[2]
            b = data[0]
        else:
            r = data[1]
            g = data[0]*0.
            b = data[0]
        nx = data[0].shape[0]
        ny = data[0].shape[1]

        rgbArray = np.zeros((nx,ny,3), 'uint8')
        for i in range(0,nx):
            for j in range(0,ny):
                    rgbArray[i][j][0] = r[i][j]*255*0.8
                    rgbArray[i][j][1] = g[i][j]*255*0.8
                    rgbArray[i][j][2] = b[i][j]*255*0.8
        im = ax.imshow(rgbArray, extent=ex)
        ax.set_ylabel(r'$y$ [pc]', fontsize=16)
        ax.set_xlabel(r'$x$ [pc]', fontsize=16)
        ax.tick_params(axis='both', labelsize=12)
        ax.text(0.6, 0.95, r'$t = $ %.2e Myr' % time, transform=ax.transAxes,
                    fontsize=18,verticalalignment='top')
        fig.tight_layout()
        fig.savefig(path+'comb_'+frame_num+'.png', format='png', dpi=200)
        plt.close(fig)


if __name__ == '__main__':

    """Setting multiprocessing capabilities"""
    import multiprocessing

    #Let's create a pool of workers, that is a set of processes that we can use to handle\
 computation.
    #num_proc = multiprocessing.cpu_count()
    num_proc = int(sys.argv[-1])
    p_workers = multiprocessing.Pool(num_proc)


    variables = [str(var) for var in sys.argv[1:-4]]
    FOLDER = sys.argv[-4]+'/'
    path = FOLDER + 'pngs/'
    frames_done = np.asarray([])
    if os.path.isdir(path)==False:
        print('hey')
        os.mkdir(path)
    else:
        frames_done = []
        for f in os.listdir(path):
            frames_done.append(f[-9:-4])
    frames_done = np.asarray(frames_done)
    n_0 = float(sys.argv[-2])*1.66e-24
    T_0 = float(sys.argv[-3])
    frames = []
    f = filter(lambda file:file[0:4]=='info' and len(np.where(frames_done==file[-9:-4])[0\
])==0 , os.listdir(FOLDER))
    f_sorted = sorted(f,key=lambda file: int(file[5:-4]))
    print(f_sorted)
    frames.append(f_sorted)
    colormaps = ['viridis','hot']
    formats = [None,'%.0e']
    for v in range(0,len(variables)):
        f = filter(lambda file:file[0:4]==variables[v]and len(np.where(frames_done==file[\
-9:-4])[0])==0, os.listdir(FOLDER))
        f_sorted = sorted(f,key=lambda file: int(file[5:-4]))
        frames.append(f_sorted)

    print(f_sorted)

    v = np.array([[0.5*n_0,4*n_0],[T_0,5e+6],[7.0e-14,9.0e-13]])
    v = np.log10(v)


    args = [([frames[k][i] for k in range(0, len(variables)+1)],path,variables,v) for i i\
n range(0, len(frames[0]))]
    p_workers.map(frame_generator, args)
