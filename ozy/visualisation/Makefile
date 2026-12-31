#=======================================================================
#                   define the compiler names
#=======================================================================

CC       = gcc
#CC       = ifort
#F90      = gfortran
F90      = ifx
#F90      =  /opt/intel/composer_xe_2015.3.187/bin/intel64/ifort
PYTHON   = python

# Enable Healpix support by default. To compile without Healpix set USE_HEALPIX=0
USE_HEALPIX ?= 1
ifeq ($(USE_HEALPIX),1)
	HEALPIX_DEFINE = -DHAVE_HEALPIX
else
	HEALPIX_DEFINE =
endif

# Add a flag for the RTPRE
RTPRE = 4

# Bytes per value of the hydro and gravity files: 8, or 4 for outputs in single
# precision such as SPHINX (their info file starts with a line on U_precision)
UPRE ?= 8

#=======================================================================
#                     additional flags
#=======================================================================

# HP_FLAGS_INTEL = -L/usr/local/shared/healpix/3.40-intel/lib/ -lchealpix -lhealpix -lcfitsio
# HP_FLAGS = -L/usr/local/shared/healpix/3.40/lib/ -I/usr/local/shared/healpix/3.40/include -lchealpix -lhealpix -lcfitsio




ifeq ($(F90),gfortran)
	export MACOSX_DEPLOYMENT_TARGET=26.0
	export CFLAGS += -mmacosx-version-min=26.0
	export FFLAGS += -mmacosx-version-min=26.0
	FPP      = gfortran -E
	FPP_F90FLAGS = -x f95-cpp-input -fPIC # -mmacosx-version-min=15.4
	ifeq ($(USE_HEALPIX),1)
		HP_FLAGS = -L/Users/currodri/Documents/codes/Healpix_3.83/lib -I/Users/currodri/Documents/codes/Healpix_3.83/include -L/Users/currodri/Documents/codes/cfitsio-4.6.2/lib -I/Users/currodri/Documents/codes/cfitsio-4.6.2/include -lchealpix -lhealpix -lcfitsio #-mmacosx-version-min=15.4
	else
		HP_FLAGS =
	endif
	F90FLAGS = -Ofast -cpp -fPIC -DIMASS -DRTPRE=${RTPRE} -DUPRE=${UPRE} ${HEALPIX_DEFINE} -ffree-line-length-256 ${HP_FLAGS} ${FFLAGS}
	#F90FLAGS = -O0 -g -fbacktrace -cpp -fPIC -DIMASS -ffree-line-length-256 ${HP_FLAGS} -DRTPRE=${RTPRE} -DUPRE=${UPRE} ${HEALPIX_DEFINE}
	FCOMP    = gfortran
    LIBS     =
endif


ifeq ($(F90),ifx)
	FPP      = gfortran -E # gfortran f90wrap temp files only. not compilation
	FPP_F90FLAGS = -x f95-cpp-input -fPIC
	ifeq ($(USE_HEALPIX),1)
		HP_FLAGS = -L/softs/healpix/3.82-ifx-2024.0/lib -I/softs/healpix/3.82-ifx-2024.0/include -lchealpix -lhealpix -lcfitsio -liomp5
	else
		HP_FLAGS =
	endif
	#F90FLAGS = -O0 -g -traceback -check bounds -cpp -fpscomp logicals -fPIC -DIMASS -DRTPRE=${RTPRE} -DUPRE=${UPRE} ${HEALPIX_DEFINE} ${HP_FLAGS} # use 1 and 0 for True and False
	F90FLAGS = -O3 -cpp -fpscomp logicals -fPIC -DIMASS -DRTPRE=${RTPRE} -DUPRE=${UPRE} ${HEALPIX_DEFINE} ${HP_FLAGS} # use 1 and 0 for True and False
	FCOMP    = intelem # for f2py
    LIBS =
endif

 

CFLAGS  = -fPIC #     ==> universal for ifort, gfortran, pgi

#=======================================================================
#=======================================================================

UNAME = $(shell uname)

ifeq (${UNAME}, Darwin)
  LIBTOOL = libtool -static -o
else
  LIBTOOL = ar src
endif

# ======================================================================
# PROJECT CONFIG, do not put spaced behind the variables
# ======================================================================
# Python module name
PYTHON_MODN = vis
# mapping between Fortran and C types
KIND_MAP = kind_map

#=======================================================================
#
#=======================================================================

VPATH = ../fortran_commons


#=======================================================================
#       List all source files required for the project
#=======================================================================

# names (without suffix), f90 sources
LIBSRC_SOURCES = local utils dictionary_module linalg_module coordinates_module \
					cooling_module read_amr_module variables_hydro variables_part\
					filtering_hydro filtering_part \
					cosmology_module ramses2map #sunset

# file names
LIBSRC_FILES = $(addsuffix .f90,${LIBSRC_SOURCES})

# object files
LIBSRC_OBJECTS = $(addsuffix .o,${LIBSRC_SOURCES})

# only used when cleaning up
LIBSRC_FPP_FILES = $(addsuffix .fpp,${LIBSRC_SOURCES})

#=======================================================================
#       List all source files that require a Python interface
#=======================================================================

# names (without suffix), f90 sources
LIBSRC_WRAP_SOURCES = dictionary_module linalg_module coordinates_module \
						cooling_module read_amr_module variables_hydro variables_part \
						filtering_hydro filtering_part \
						cosmology_module ramses2map #sunset

# file names
LIBSRC_WRAP_FILES = $(addsuffix .f90,${LIBSRC_WRAP_SOURCES})

# object files
LIBSRC_WRAP_OBJECTS = $(addsuffix .o,${LIBSRC_WRAP_SOURCES})

# fpp files
LIBSRC_WRAP_FPP_FILES = $(addsuffix .fpp,${LIBSRC_WRAP_SOURCES})

#=======================================================================
#                 Relevant suffixes
#=======================================================================

.SUFFIXES: .f90 .fpp

#=======================================================================
#
#=======================================================================

.PHONY: all clean

%.o: %.mod


all: _${PYTHON_MODN}_pkg.so


clean:
	-rm -f ${LIBSRC_OBJECTS} ${LIBSRC_FPP_FILES} libsrc.a \
	_${PYTHON_MODN}_pkg.so *.mod *.fpp f90wrap*.f90 f90wrap*.o *.o ${PYTHON_MODN}.py
	-rm -rf ${PYTHON_MODN}_pkg/
	-rm -rf src.*/ .f2py_f2cmap .libs/ __pycache__/
	-rm *cpython*.so


.f90.o:
	${F90} ${F90FLAGS} -c $< -o $@


.c.o:
	${CC} ${CFLAGS} -c $< -o $@


.f90.fpp:
	${FPP} ${FPP_F90FLAGS} $<  -o $@


libsrc.a: ${LIBSRC_OBJECTS}
	${LIBTOOL} $@ $?

_${PYTHON_MODN}_pkg.so: libsrc.a ${LIBSRC_FPP_FILES}
	f90wrap -m ${PYTHON_MODN}_pkg ${LIBSRC_WRAP_FPP_FILES} -k ${KIND_MAP} -v -P
	f2py-f90wrap --fcompiler=$(FCOMP) --build-dir . -c -m _${PYTHON_MODN}_pkg -L. \
	-lsrc f90wrap*.f90 ${HP_FLAGS}

