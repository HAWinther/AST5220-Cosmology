# Cosmology II
## The Cosmic Microwave Background and the Large Scale Structure of our Universe in theory and practice

This repository contains C++ templates for making an Einstein-Boltzmann solver (a CAMB like code). This is used for the course AST5220 "Cosmology II" at ITA University of Oslo. The aim of this course is for students to learn both the theory, the physics and the numerics. We derive all the equations and discuss the physics in the lectures and then the students have to implement and solve them in a numerical code that will ultimately lead to matter and CMB power spectra. 

The template is written in C++. You are free to do the project in another language (and you do not have to use the template at all), but the course website and the help we can give you assume this C++ template.

# Website
All relevant information about the project and the different milestones can be found on this [website](https://cmb.wintherscoming.no/).

# Compiling

Compile the code running [ make ]. To compile it on your own computer you need to install the [GSL library](https://www.gnu.org/software/gsl/) first. See below for instructions if you have not installed a library like this before.

The code runs from src/Main.cpp, with one function per milestone. Run it as [ ./cmb 1 ] for Milestone I, [ ./cmb 2 ] for Milestone II and so on. Optional extra arguments set the number of MCMC steps per chain and the number of chains: [ ./cmb 1 500 1 ] is a quick test run. Before you have implemented anything it will crash with "Error: Spline eta has not been created". That is fine, it's one of your tasks to implement this.

# Fitting to data (new in 2026)

From Milestone I on you will use your code to fit cosmological parameters to real data. Everything you need for this is supplied, so you can concentrate on the physics:

* src/Likelihood.h: the likelihoods (chi2) for Pantheon+ supernovae, DESI DR2 BAO, cosmic chronometers, f sigma8 from redshift-space distortions, and binned Planck TT with a lensing correction, plus a Metropolis MCMC sampler (run\_mcmc). You do not need to change this file, but read it together with "Fitting a model to data" on the Milestone I page.
* src/Main.cpp: all the fits asked for on the milestone pages, already set up. They work as soon as the functions they call in your classes are implemented (H\_of\_x and get\_transverse\_comoving\_distance\_of\_x for Milestone I, get\_rd and get\_theta\_star for Milestone II, and so on). The places where you have to add something are marked TODO.
* data/: the data files (see the header of each file and the milestone pages).
* analyse\_chains.py: reads the chains in chains/ and prints the best fit, means, 68% intervals, the Gelman-Rubin convergence test and the effective number of samples, and makes a triangle plot. Example: [ python3 analyse\_chains.py chains/chain\_SN\_*.txt --plot triangle\_SN.png ]
* src/ODESolver.h: a new method solve\_stiff, used exactly like solve. Use it for the perturbations after tight coupling in Milestone III (see the comment in Perturbations.cpp).

The Pantheon+ covariance (data/PantheonPlusSH0ES\_STAT+SYS.cov) is 33 MB and takes a few seconds to read and invert; this happens once at the start of a run.

See Examples.cpp - and run the examples as [ make examples; ./examples ; ] - for examples on how to make splines, solve ODEs and the functionality of the stuff supplied with this template.

For the last milestone you need to compute spherical bessel functions (see the function j\_ell(n, x) in Utils.cpp). There are several options for this: if you have a C++17 compiler (use -std=c++17 instead of c++11 in the Makefile) then you can use std::sph\_bessel(n, x) from the C++ standard library. Otherwise the GSL library provides a function gsl\_sf\_bessel\_jl(n, x) for this that we use in the template. This implementation has problems with underflow for small x and large n, but we correct this using known asymptotical expressions. The last option is to use another library like for example the [Complex Bessel](https://github.com/joeydumont/complex_bessel) library.

# Milestone V (optional, new in 2026): non-linear structure formation

An optional, ungraded milestone for after the course: a particle-mesh N-body code seeded with your own linear P(k), halo finding, the halo mass function vs Press-Schechter and Sheth-Tormen, halofit, and a fit of sigma8 and OmegaM to the CCCP X-ray cluster counts. See the Milestone V page on the website.

* src/HaloMassFunction.{h,cpp}, src/Halofit.{h,cpp}: used by [ ./cmb 5 ] (no extra libraries needed). [ ./cmb 5 0 ] skips the cluster fit.
* src/NBody.{h,cpp}, src/NBodyMain.cpp: the N-body code. It is a separate program built with [ make nbody ] and is the only part of the project that needs [FFTW](https://www.fftw.org/) ([ brew install fftw ] or [ sudo apt install libfftw3-dev ]). Plain [ make ] does not need FFTW.
* data/cccp\_lowz\_clusters.txt, data/cccp\_lowz\_volume.txt: the cluster sample and its survey volume.
* plot\_milestone5.py: makes all the figures, e.g. [ python3 plot\_milestone5.py --sims output --L 500 --npart 256 ]

# How to install GSL

On a Mac the easiest is [ brew install gsl ], on Linux use your package manager (e.g. [ sudo apt install libgsl-dev ]). On Windows we recommend using WSL (Windows Subsystem for Linux) and then following the Linux instructions. You can also install it directly from source as follows:

- Go to the home directory:

cd $HOME

- Make a local folder to hold libraries:

mkdir local

- Enter this directory:

cd local

- Download the code (if you don't have wget you need to get the file to this dir by other means):

wget https://ftp.gnu.org/gnu/gsl/gsl-2.8.tar.gz

- Untar the code:

tar -xvf gsl-2.8.tar.gz

- You should now have the gsl-2.8 folder. Enter it:

cd gsl-2.8

- Run the configure script:

./configure --prefix=$HOME/local

- Compile and install it:

make ; make install

- In the CMB code Makefile change the include and lib paths to point to the library:

INC  = -I$(HOME)/local/include
LIBS = -L$(HOME)/local/lib -lgsl -lgslcblas

- If this fails with "libgsl.so not found" then run the command:

export LD\_LIBRARY\_PATH="$LD\_LIBRARY\_PATH:$HOME/local/lib"

and try to run ./cmb again and it should work. To avoid having
to run this command every time you open a new terminal open
the $HOME/.bashrc file and add this line to the end of the file
and it will load every time you open a new window.

