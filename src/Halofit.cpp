#include "Halofit.h"
#include <cmath>

//====================================================
// sigma^2(R) = int D^2 Delta^2_L(k, z=0) exp(-k^2 R^2) dln k
//====================================================
double Halofit::sigma2_gauss(double R) const{
  //=============================================================================
  // TODO: compute the integral. Integrate in ln k (e.g. Simpson with ~3000 points
  // from k = 1e-4 to 1e3 h/Mpc). The Gaussian cuts off the integrand quickly for
  // kR > a few, so you can stop when (kR)^2 > 200.
  //=============================================================================
  (void) R;
  return 0.0;
}

//====================================================
// Find k_sigma, n_eff and C
//====================================================
void Halofit::set_redshift(double zz, double DD){
  z = zz; D = DD;
  // OmegaM(z) for flat LCDM, used in the fitting formula below
  double a3 = pow(1+z,3);
  Omz = OmegaM*a3/(OmegaM*a3 + 1 - OmegaM);

  //=============================================================================
  // TODO:
  //  1. Find R where sigma2_gauss(R) = 1, e.g. by bisection in ln R between
  //     R = 1e-4 and 1e3 Mpc/h (sigma^2 decreases monotonically with R). k_sigma = 1/R.
  //  2. n_eff and C from finite differences of ln sigma^2 in ln R around that R,
  //     with a step of about 0.02 in ln R:
  //       dln sigma^2/dln R   ~ [s(+e) - s(-e)]/(2e)
  //       d^2ln sigma^2/dln R^2 ~ [s(+e) - 2 s(0) + s(-e)]/e^2
  // Test (Planck, sigma8 = 0.82): z = 0: k_sigma = 0.36 h/Mpc, n_eff = -1.74, C = 0.35
  //                               z = 1: k_sigma = 0.87 h/Mpc, n_eff = -2.00, C = 0.25
  //=============================================================================
  ksig = 1.0;
  n = -2.0;
  C = 0.0;
}

//====================================================
// The halofit formula (supplied). The numbers are the fitted coefficients of
// Takahashi et al. (2012), their appendix, for w = -1.
//====================================================
double Halofit::P_nonlinear(double k) const{
  const double n2 = n*n, n3 = n2*n, n4 = n3*n;
  // Coefficients of the one-halo term
  double an = pow(10, 1.5222 + 2.8553*n + 2.3706*n2 + 0.9903*n3 + 0.2250*n4 - 0.6038*C);
  double bn = pow(10, -0.5642 + 0.5864*n + 0.5716*n2 - 1.5474*C);
  double cn = pow(10, 0.3698 + 2.0404*n + 0.8161*n2 + 0.5869*C);
  double gn = 0.1971 - 0.0843*n + 0.8460*C;
  double nun = pow(10, 5.2105 + 3.6902*n);
  // Coefficients of the two-halo term
  double alpha = fabs(6.0835 + 1.3373*n - 0.1959*n2 - 5.5274*C);
  double beta = 2.0379 - 0.7354*n + 0.3157*n2 + 1.2490*n3 + 0.3980*n4 - 0.1682*C;
  // Weak dependence on OmegaM(z)
  double f1 = pow(Omz, -0.0307), f2 = pow(Omz, -0.0585), f3 = pow(Omz, 0.0743);

  double PL = D*D*Pk0(k);
  double DL = k*k*k*PL/(2*M_PI*M_PI);          // Delta^2_L
  double y = k/ksig, fy = y/4.0 + y*y/8.0;
  // Two-halo term: the linear power, boosted on quasi-linear scales and cut off at y >> 1
  double DQ = DL*pow(1+DL, beta)/(1+alpha*DL)*exp(-fy);
  // One-halo term
  double DHp = an*pow(y, 3*f1)/(1 + bn*pow(y, f2) + pow(cn*f3*y, 3-gn));
  double DH = DHp/(1 + nun/(y*y));
  return (DQ + DH)*2*M_PI*M_PI/(k*k*k);
}
