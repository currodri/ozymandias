"""

UTILITIES FOR RAMSES MOVIES

The functions contained in this script are based on the code with the same name by
Sergio Martin-Alvarez and on the map2mp4.py from the RAMSES Pytho Utilities.

Edited: Curro Rodriguez Montero (currodri@gmail.com)

"""
import numpy
import sys
import fortranfile
def a2z(a):
    z = 1./a - 1.
    return z

def load_map(args, k, i, mapkind=None):
    if mapkind is None:
        kind = [item for item in args.kind.split(' ')]
        # Define map path
        map_file = "%s/movie%d/%s_%05d.map" % (args.dir, int(args.proj), kind[k], i)
    else:
        map_file = "%s/movie%d/%s_%05d.map" % (args.dir, int(args.proj), mapkind, i)
        
    # Read image data
    f = fortranfile.FortranFile(map_file)
    [t, dx, dy, dz] = f.readReals('d')
    [nx,ny] = f.readInts()
    dat = f.readReals()
    f.close()

    return dat

def load_sink(dir,i):
    # Setting dummy values
    sink_id, sink_m, sink_x, sink_y, sink_z = [-1 for a in xrange(5)]
    # Defnining sink path
    sink_file = "%s/movie1/sink_%05d.txt" % (dir, i)
    try:
        with warnings.catch_warnings(): # Load sink id, mass and position
            warnings.simplefilter("ignore")
            sink_id, sink_m,sink_x,sink_y,sink_z = numpy.loadtxt(sink_file, delimiter=',',usecols=(0,1,2,3,4),unpack=True)
            plot_sinks = True
    except ValueError: # Catch if no sinks exist (for sink creation)
        plot_sinks = False
    except IOError: # Sink file missing
        print("No sink file")
        plot_sinks = False
    
    return plot_sinks, sink_id, sink_m, [sink_x, sink_y, sink_z]

def load_namelist_info(args):
    proj_list = [int(item) for item in args.proj.split(' ')]
    proj_ind = int(proj_list[0])-1
    
    if args.namelist == '':
        namelist = args.dir + '/output_00002/namelist.txt'
    else: # Non-default namelist
        namelist = args.namelist

    try:
        nmlf = open(namelist)
    except IOError:
        print("No namelist found! Aborting!")
        sys.exit()
    
    sink_flag = False
    cosmo = False
    # Loading parameters from the namelist
    for i, line in enumerate(nmlf):
        if line.split('=')[0] == 'xcentre_frame':
            xcentre_frame = numpy.array(line.split('=')[1].split(','),dtype=float)
        if line.split('=')[0] == 'ycentre_frame':
            ycentre_frame = numpy.array(line.split('=')[1].split(','),dtype=float)
        if line.split('=')[0] == 'zcentre_frame':
            zcentre_frame = numpy.array(line.split('=')[1].split(','),dtype=float)
        if line.split('=')[0] == 'deltax_frame':
            deltax_frame = numpy.array(line.split('=')[1].split(','),dtype=float)
        if line.split('=')[0] == 'deltay_frame':
            deltay_frame = numpy.array(line.split('=')[1].split(','),dtype=float)
        if line.split('=')[0] == 'deltaz_frame':
            deltaz_frame = numpy.array(line.split('=')[1].split(','),dtype=float)
        if line.split('=')[0] == 'boxlen':
            boxlen = float(line.split('=')[1])
        if line.split('=')[0] == 'proj_axis':
            proj_axis = line.split('=')[1]
        if line.split('=')[0] == 'nw_frame':
            nx = int(line.split('=')[1])
        if line.split('=')[0] == 'nh_frame':
            ny = int(line.split('=')[1])
        if line.split('=')[0] == 'imovout':
            max_iter = int(line.split('=')[1])
        if (line.split('=')[0] == 'sink') and (line.split('=')[1][:-1] == '.true.'):
            sink_flag = True
        if (line.split('=')[0] == 'cosmo') and (line.split('=')[1][:-1] == '.true.'):
            cosmo = True
            boxlen = 1.
        if line.split('=')[0] == 'levelmax_frame':
            levelmax = int(line.split('=')[1])

    return xcentre_frame, ycentre_frame, zcentre_frame, deltax_frame, deltay_frame, deltaz_frame, \
            boxlen, proj_axis, nx, ny, max_iter, sink_flag, cosmo, levelmax

def load_units(i, args):
    if type(args.proj) == str:
        proj_list = [int(item) for item in args.proj.split(' ')]
    else:
        proj_list = [args.proj]
    proj_ind = int(proj_list[0])-1

    infof = open('{dir}/movie{proj}/info_{num:05d}.txt'.format(dir=args.dir, proj=proj_list[0], num=i))
    for j, line in enumerate(infof):
        if j == 15:
            unit_l = float(line.split()[2])
        if j == 16:
            unit_d = float(line.split()[2])
        if j == 17:
            unit_t = float(line.split()[2])
        if j> 18:
            break
    unit_m = unit_d*unit_l**3/2e33 # in MSun

    return unit_l, unit_d, unit_t, unit_m
