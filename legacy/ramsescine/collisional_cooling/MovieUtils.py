"""

UTILITIES FOR RAMSES MOVIES

The functions contained in this script are based on the code with the same name by
Sergio Martin-Alvarez.

Edited: Curro Rodriguez Montero (currodri@gmail.com)

"""

# Import libraries

import numpy as np
# from scipy.io import FortranFile
import fortranfile

# Functions

def readmap_from_file(mappath, convFac):
    with open(mappath,'r') as mapfile:
        ig = np.fromfile(mapfile, dtype=np.int32, count=1)
        aexp, dx, dy, dz = np.fromfile(mapfile, dtype=np.float64, count=4)
        ig, ig, nx, ny = np.fromfile(mapfile, dtype=np.int32, count=4)
        # if (nx != ny): 
        #     print("Warning: X-Y dimensions are different")
        nn = nx
        OrgData = np.fromfile(mapfile, dtype=np.float32)
        data = OrgData
        data = data[2:-1]
        data = data.reshape(ny,nx)
        pf = data * convFac
    ds = np.array([dx, dy, dz])
    ns = np.array([ny, nx])
    return pf, ds, ns, aexp

def read_infofile(infopath):
    
    aexp = 0.0
    cosmo = True
    # Open info file and read the units conversion factors from it
    with open(infopath,'r') as infofile:
        cc = 1
        while cc < 20:
            newline = infofile.readline()
            linehead = newline[0:11].strip()
            if (linehead == "aexp")  : aexp  = float(newline[13:].strip()) # Scale factor
            if (linehead == "time")  : ctime = float(newline[13:].strip()) # Time
            if (linehead == "unit_l"): lfac  = float(newline[13:].strip()) # Code unit length
            if (linehead == "unit_d"): dfac  = float(newline[13:].strip()) # Code unit density
            if (linehead == "unit_t"): tfac  = float(newline[13:].strip()) # Code unit time
            if (linehead == "omega_l"): omega_l  = float(newline[13:].strip()) # Omega Lambda
            cc = cc + 1
    if omega_l == 0:
        cosmo = False
    return cosmo, lfac, dfac, tfac, aexp, ctime

def generate_convFac(lfac, dfac, tfac, namevar,extra_fact=1.0):

    # Gas density (g/cm**3)
    if namevar == 'code_density':
        convFac = dfac
    # Gas temperature (K)
    elif namevar == 'code_temperature':
        convFac = 1.0
    # Mass (Msun)
    elif namevar == 'code_mass':
        convFac = dfac*(((lfac**2)/(2.0e33))*lfac)
    elif namevar == 'code_energy_density':
        convFac = dfac * (lfac/tfac)**2
    # Metallicity (dimensionless), but in solar units
    elif namevar == 'code_metallicity':
        convFac = 1.0/0.02
    elif namevar == 'code_velocity':
        convFac = (lfac/tfac)
    elif namevar == 'dimensionless':
        convFac = 1.0
    else:
        print( "Variable not found, maintaining code units: "+str(namevar))
        convFac = 1.0
    return convFac*extra_fact