#ifndef _NBODY_HEADER
#define _NBODY_HEADER
//====================================================================================
// Milestone V: a particle-mesh (PM) N-body code. Needs FFTW (compile with make nbody).
//
// Units (the usual ones in N-body codes, so that all numbers are of order unity):
//   comoving positions x          in Mpc/h, inside a periodic box [0, L)^3
//   time                          in units of 1/H0, so H(a) = H0 E(a) -> E(a)
//   canonical momentum p = a^2 dx/dt   in H0 Mpc/h (= 100 km/s)
//   masses                        in Msun/h
//
// Equations of motion in the scale factor a (flat LCDM, radiation ignored):
//   dx/da = p / (a^3 E(a))
//   dp/da = - grad(psi) / (a^2 E(a)),   nabla^2 psi = (3/2) OmegaM delta
// (the Newtonian potential is phi = psi/a).
//
// The parts marked TODO are yours. See the Milestone V page and the page
// "Non-linear structure formation" for the algorithms.
//====================================================================================
#include <fftw3.h>
#include <vector>
#include <string>
#include <functional>

typedef std::vector<float> FVec;   // float: 16.7 million particles x 6 numbers = 400 MB

//====================================================================================
// A 3D grid of N^3 cells in the memory layout FFTW wants for an in-place real-to-complex
// transform: the last dimension is padded from N to 2(N/2+1) floats. After the forward
// transform the same memory holds N x N x (N/2+1) complex numbers delta(k).
// (Supplied: you do not need to change this.)
//====================================================================================
struct Mesh{
  int N;              // cells per dimension
  long Nz2;           // padded length of the last dimension, 2(N/2+1)
  float *data;        // the grid
  fftwf_plan fwd;     // real -> complex (unnormalised)
  fftwf_plan bwd;     // complex -> real (unnormalised: divide by N^3 yourself)
  Mesh(int N);
  ~Mesh();
  inline float &r(int i, int j, int k){ return data[((size_t)i*N + j)*Nz2 + k]; }                          // real space
  inline fftwf_complex &c(int i, int j, int k){ return ((fftwf_complex*)data)[((size_t)i*N + j)*(N/2+1) + k]; } // Fourier space, k <= N/2
  void zero();
};
// The integer wavenumber of grid index i: 0, 1, ..., N/2, -N/2+1, ..., -1 (FFTW order).
// The physical wavenumber is k = 2 pi/L * kindex(i, N).
inline int kindex(int i, int N){ return i <= N/2 ? i : i - N; }

//====================================================================================
// The linear growth factor D(a) (normalised to D(1) = 1) and the growth rate
// f = dlnD/dlna for flat LCDM, from the growth ODE (supplied)
//====================================================================================
struct Growth{
  double OmegaM;
  std::vector<double> lna, D, dD;
  Growth(double OmegaM);
  double operator()(double a) const;   // D(a)
  double f(double a) const;            // f(a)
};

//====================================================================================
// The simulation
//====================================================================================
class NBodySimulation{
  public:
    // Box size L (Mpc/h), Npart^3 particles, Nmesh^3 cells for the gravity mesh
    NBodySimulation(double L, int Npart, int Nmesh, double OmegaM);

    double L, OmegaM;
    int Npart, Nmesh;
    long Np3;                     // total number of particles, Npart^3
    double mpart;                 // particle mass in Msun/h
    FVec x, p;                    // positions and momenta: x[3*i + dim]

    // Hubble rate E(a) = H(a)/H0 (flat LCDM, no radiation)
    double E_of_a(double a) const;

    // Initial conditions: Gaussian random field with the linear P(k) (at z = 0, scaled
    // with D(a_ini)) and Zel'dovich displacements. Pk0 is the linear P(k) at z = 0 in h-units.
    void initial_conditions(std::function<double(double)> Pk0, double a_ini, unsigned seed);

    // Cloud-in-cell assignment of the particles to the density contrast delta on m
    void cic_density(Mesh &m) const;
    // Cloud-in-cell interpolation of a real-space grid to the position xp
    double cic_interpolate(Mesh &m, const float *xp) const;

    // Compute the force from the particles' current positions and kick the momenta:
    //   p -> p + F * K,  K = int da / (a^2 E(a)) over the kick interval.
    // If pkfile is not empty, also write the power spectrum (positions at scale factor a).
    void kick(double K, Mesh &dens, Mesh &work, std::string pkfile = "", double a = 1.0);
    // Move the particles: x -> x + p * Dr,  Dr = int da / (a^3 E(a)) over the drift interval
    void drift(double Dr);

    // Power spectrum estimator from the delta(k) on the mesh (after the forward FFT)
    void power_spectrum(Mesh &m, std::string filename, double a) const;

    // Friends-of-friends halo finder. b = linking length in units of the mean
    // particle separation (b = 0.2 is the standard choice), nmin = smallest halo kept
    void friends_of_friends(double b, int nmin, std::string filename) const;

    // Projected particle counts in a slab z < thickness, on a 512^2 image (binary floats)
    void write_slice(double thickness, std::string filename) const;

    // Run from a_ini to a = 1 with nsteps leapfrog steps uniformly spaced in ln a.
    // Writes P(k), halo catalogues and slices at the redshifts zout.
    void run(double a_ini, int nsteps, std::vector<double> zout, std::string outdir);
};
#endif
