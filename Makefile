# Hans A. Winther (2020) (hans.a.winther@gmail.com)

SHELL := /bin/bash

# Set compiler (use =c++17 if you have this availiable)
CC = g++ -std=c++17 

# Paths to GSL library
INC  = -I/mn/stornext/u3/hansw/winther/local/include
LIBS = -L/mn/stornext/u3/hansw/winther/local/lib -lgsl -lgslcblas

#=======================================================
# Options
#=======================================================
OPTIONS = 

# Add bounds checking
OPTIONS += -D_GLIBCXX_DEBUG   # bounds checking: keep on while developing; comment out (make clean) for long MCMC/fit runs, it makes the code a few times slower

# Show warnings if atempting to evaluate a spline out of bounds
OPTIONS += -D_SPLINE_WARNINGS_ON

# Show info about the solution as we integrate
# OPTIONS = -D_FIDUCIAL_VERBOSE_ODE_SOLVER_TRUE

# Add OpenMP parallelization
# OPTIONS += -D_USEOPEMP
# CC += -fopenmp

#=======================================================

C = -O3 -g $(OPTIONS)

#=======================================================

VPATH=src/
TARGETS := cmb
all: $(TARGETS)

# OBJECT FILES
OBJS = Main.o Utils.o BackgroundCosmology.o RecombinationHistory.o Perturbations.o PowerSpectrum.o Spline.o ODESolver.o HaloMassFunction.o Halofit.o

# DEPENDENCIES
Main.o                  : BackgroundCosmology.h RecombinationHistory.h Perturbations.h PowerSpectrum.h Likelihood.h HaloMassFunction.h Halofit.h
HaloMassFunction.o      : HaloMassFunction.h Spline.h
Halofit.o               : Halofit.h
NBody.o                 : NBody.h
NBodyMain.o             : NBody.h
Spline.o                : Spline.h
ODESolver.o             : ODESolver.h
Utils.o                 : Utils.h Spline.h ODESolver.h
BackgroundCosmology.o   : BackgroundCosmology.h Utils.h Spline.h ODESolver.h
RecombinationHistory.o  : RecombinationHistory.h BackgroundCosmology.h
Perturbations.o         : Perturbations.h BackgroundCosmology.h RecombinationHistory.h
PowerSpectrum.o         : PowerSpectrum.h BackgroundCosmology.h RecombinationHistory.h Perturbations.h
Examples.o              : Utils.h Spline.h ODESolver.h

examples: Examples.o Utils.o Spline.o ODESolver.o
	${CC} -o $@ $^ $C $(INC) $(LIBS)

#=======================================================
# Milestone V (optional): the N-body code needs FFTW (single precision, with threads)
# and OpenMP. Only "make nbody" needs FFTW; "make" builds cmb without it.
# On a Mac with Homebrew add -I/opt/homebrew/include and -L/opt/homebrew/lib (Apple
# Silicon) to the lines below. The N-body code is compiled without the bounds checking
# in OPTIONS, which would make it many times slower. See "Fast Fourier transforms" on the numerical methods page.
#=======================================================
FFTW_INC  =
FFTW_LIBS = -lfftw3f_threads -lfftw3f -lm

nbody: src/NBody.cpp src/NBodyMain.cpp src/NBody.h
	${CC} -O3 -fopenmp -o $@ src/NBody.cpp src/NBodyMain.cpp $(FFTW_INC) $(FFTW_LIBS)
	@mkdir -p output

cmb: $(OBJS)
	${CC} -o $@ $^ $C $(INC) $(LIBS)
	@mkdir -p chains

%.o: %.cpp
	${CC}  -c -o $@ $< $C $(INC) 

clean:
	rm -rf $(TARGETS) nbody *.o

