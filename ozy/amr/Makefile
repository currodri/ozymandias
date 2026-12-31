#=======================================================================
#                   define the compiler names
#=======================================================================

CC       = gcc
#CC       = ifort
#F90      = gfortran
F90      = ifx
#F90      =  /opt/intel/composer_xe_2015.3.187/bin/intel64/ifort
PYTHON   = python

RTPRE = 4
# Bytes per value of the hydro and gravity files: 8, or 4 for outputs in single
# precision such as SPHINX (their info file starts with a line on U_precision)
UPRE ?= 8

#=======================================================================
#                     additional flags
#=======================================================================
ifeq ($(F90),gfortran)
	export MACOSX_DEPLOYMENT_TARGET=26.0
	export CFLAGS += -mmacosx-version-min=26.0
	export FFLAGS += -mmacosx-version-min=26.0
    FPP      = gfortran -E
    FPP_F90FLAGS = -x f95-cpp-input -fPIC
    F90FLAGS = -O0 -g -fbacktrace -fcheck=all -fPIC -cpp -ffree-line-length-256 -DIMASS -DRTPRE=${RTPRE} -DUPRE=${UPRE} ${FFLAGS}
    F90FLAGS = -Ofast -fPIC -cpp -ffree-line-length-256 -DIMASS -DRTPRE=$(RTPRE) -DUPRE=${UPRE} ${FFLAGS}
    FCOMP    = gfortran
    LIBS     =
endif

ifeq ($(F90),ifx)

	FPP      	 = gfortran -E # gfortran f90wrap temp files only. not compilation
	FPP_F90FLAGS = -x f95-cpp-input -fPIC
	F90FLAGS 	 = -O3 -cpp -fp-model source -fPIC -DIMASS -DRTPRE=$(RTPRE) -DUPRE=$(UPRE) # use 1 and 0 for True and False
	#F90FLAGS 	 = -O0 -check bounds -g -traceback -cpp -fpscomp logicals -fPIC -DIMASS -DRTPRE=$(RTPRE) -DUPRE=${UPRE} # use 1 and 0 for True and False
    FCOMP    	 = intelem # for f2py
    LIBS =
endif

$(info Using F90 compiler: $(F90))
$(info F90FLAGS = $(F90FLAGS))
$(info FCOMP    = $(FCOMP))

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
PYTHON_MODN = amr2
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
					cooling_module read_amr_module variables_hydro statistics\
					filtering_hydro \
					profiles_module integrator_module export_module \
					
# object files (no prefix needed)
LIBSRC_OBJECTS = $(addsuffix .o,${LIBSRC_SOURCES})

# only used when cleaning up
LIBSRC_FPP_FILES = $(addsuffix .fpp,${LIBSRC_SOURCES})

#=======================================================================
#       List all source files that require a Python interface
#=======================================================================

# names (without suffix), f90 sources
LIBSRC_WRAP_SOURCES = dictionary_module linalg_module coordinates_module cooling_module \
						read_amr_module variables_hydro statistics filtering_hydro\
						profiles_module integrator_module export_module
# file names
LIBSRC_WRAP_FILES = $(addsuffix .f90,${LIBSRC_WRAP_SOURCES})

# object files
LIBSRC_WRAP_OBJECTS = $(addsuffix .o,${LIBSRC_WRAP_SOURCES})

# fpp files
LIBSRC_WRAP_FPP_FILES = $(addsuffix .fpp,${LIBSRC_WRAP_SOURCES})

$(info VPATH = $(VPATH))
$(info LIBSRC_OBJECTS = $(LIBSRC_OBJECTS))
$(info LIBSRC_FILES = $(LIBSRC_FILES))

#=======================================================================
#                 Relevant suffixes
#=======================================================================
MAKEFLAGS += -r 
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
	f90wrap -m ${PYTHON_MODN}_pkg ${LIBSRC_WRAP_FPP_FILES} -k ${KIND_MAP} -P
	f2py-f90wrap --fcompiler=$(FCOMP) --build-dir . -c -m _${PYTHON_MODN}_pkg -L. -lsrc f90wrap*.f90

