#ifndef _HALOFIT_HEADER
#define _HALOFIT_HEADER
#include <functional>

//====================================================================================
// Milestone V: the non-linear matter power spectrum from halofit
// (Smith et al. 2003, MNRAS 341, 1311, with the revised fit of Takahashi et al. 2012,
// ApJ 761, 152). Flat LCDM only (w = -1).
//
// Halofit is a fitting formula calibrated on N-body simulations. It writes the
// non-linear power as a sum of a "two-halo" term (the linear power, slightly modified)
// and a "one-halo" term (power from the density profiles inside halos). Everything
// depends on the linear power spectrum only through three numbers at each redshift:
//   k_sigma : the non-linear scale, where the Gaussian-smoothed variance is 1:
//             sigma^2(R) = int Delta^2_L(k) exp(-k^2 R^2) dln k = 1  at R = 1/k_sigma
//   n_eff   : the effective slope there,  n_eff = -3 - dln sigma^2 / dln R
//   C       : the curvature there,         C = - d^2 ln sigma^2 / dln R^2
// where Delta^2_L(k) = k^3 P_L(k)/(2 pi^2) is the dimensionless linear power.
//
// Units: k in h/Mpc, P in (Mpc/h)^3.
//====================================================================================
class Halofit{
  public:
    using PkFunc = std::function<double(double)>;  // linear P(k) at z = 0
    Halofit(PkFunc Pk0, double OmegaM) : Pk0(Pk0), OmegaM(OmegaM) {}
    // Compute k_sigma, n_eff and C at redshift z. D = D(z)/D(0) is the linear growth
    // factor, and z is also needed for OmegaM(z) in the fitting formula
    void set_redshift(double z, double D);
    // The non-linear power at the redshift set above (call set_redshift first)
    double P_nonlinear(double k) const;
    double k_sigma() const { return ksig; }
    double neff() const { return n; }
    double curvature() const { return C; }
  private:
    double sigma2_gauss(double R) const;  // Gaussian-smoothed variance at the current D
    PkFunc Pk0;
    double OmegaM, z = 0, D = 1, ksig = 0, n = 0, C = 0, Omz = 0;
};
#endif
