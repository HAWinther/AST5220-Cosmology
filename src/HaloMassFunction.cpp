#include "HaloMassFunction.h"
#include <cmath>
#include <vector>
#include <stdexcept>

//====================================================
// The Fourier transform of a spherical top-hat of radius R, as a function of y = kR.
// For small y we use the Taylor series to avoid cancellations (sin y - y cos y ~ y^3/3).
//====================================================
static double W_tophat(double y){
  if(y < 1e-3) return 1.0 - y*y/10.0;
  return 3.0*(sin(y) - y*cos(y))/(y*y*y);
}

//====================================================
// Constructor: make a spline of ln sigma(ln M) so that sigma(M) and its derivative
// (which enters dn/dlnM) are fast and smooth.
//====================================================
HaloMassFunction::HaloMassFunction(PkFunc Pk0, double OmegaM, double kmin, double kmax)
  : Pk0(Pk0), OmegaM(OmegaM), kmin(kmin), kmax(kmax){

  //=============================================================================
  // TODO: Tabulate ln sigma(R(M)) for ln M from about ln(1e6) to ln(1e18) Msun/h
  // (a few hundred points is enough: sigma(M) is a smooth function) and create
  // the spline lnsigma_of_lnM. Test: sigma_R_integral(8.0) should equal your sigma8.
  //=============================================================================
  // ...
  // ...
}

// Lagrangian radius: the sphere of mean matter density that contains the mass M
double HaloMassFunction::R_of_M(double M) const{
  //=============================================================================
  // TODO: R = (3 M / (4 pi rho_m))^(1/3)
  // Test: M = 1e14 Msun/h with OmegaM = 0.3 gives R = 6.6 Mpc/h
  //=============================================================================
  return 0.0;
}

double HaloMassFunction::sigma_R_integral(double R) const{
  //=============================================================================
  // TODO: sigma^2(R) = int k^3 P(k) W^2(kR) / (2 pi^2) dln k  from kmin to kmax.
  // Integrate in ln k (the integrand is smooth there), e.g. with Simpson's rule
  // and a few thousand points: the top-hat window oscillates for kR > 1.
  //=============================================================================
  return 0.0;
}

double HaloMassFunction::sigma_of_M(double M) const{ return exp(lnsigma_of_lnM(log(M))); }
double HaloMassFunction::dlnsigma_dlnM(double M) const{ return lnsigma_of_lnM.deriv_x(log(M)); }

//====================================================
// Multiplicity functions f(nu) with nu = delta_c/sigma
//====================================================
double HaloMassFunction::f_PS(double nu){
  //=============================================================================
  // TODO: Press-Schechter: f(nu) = sqrt(2/pi) nu exp(-nu^2/2)
  // (this includes the famous "fudge factor" 2 from the excursion-set derivation)
  //=============================================================================
  (void) nu;
  return 0.0;
}

double HaloMassFunction::f_ST(double nu){
  //=============================================================================
  // TODO: Sheth-Tormen: f(nu) = A sqrt(2a/pi) [1 + (a nu^2)^(-p)] nu exp(-a nu^2/2)
  // with A = 0.3222 (normalisation, so that all mass is in halos), a = 0.707
  // (fitted to simulations; reduces the effective threshold to sqrt(a) delta_c)
  // and p = 0.3 (more small halos than PS, from ellipsoidal collapse).
  // Test: f_ST(1) = 0.3202 and f_PS(1) = 0.4839
  //=============================================================================
  (void) nu;
  return 0.0;
}

double HaloMassFunction::dndlnM(double M, double D, const std::string &model) const{
  //=============================================================================
  // TODO: dn/dlnM = rho_m / M * f(nu) * |dln sigma / dln M|, with nu = delta_c/(D sigma(M))
  // Test (Planck cosmology, sigma8 = 0.82, z = 0, ST): dn/dlnM = 4.2e-5 (h/Mpc)^3 and sigma = 0.94 at M = 1e14 Msun/h (PS: 5.4e-5)
  //=============================================================================
  (void) M; (void) D; (void) model;
  return 0.0;
}

// n(>M) = int_M^Mmax dn/dlnM dlnM   (Simpson in ln M)
double HaloMassFunction::n_greater(double M, double D, const std::string &model, double Mmax) const{
  const int n = 400; double a = log(M), b = log(Mmax), h = (b-a)/n, s = 0;
  for(int i = 0; i <= n; i++) s += dndlnM(exp(a+i*h), D, model) * ((i==0||i==n) ? 1.0 : (i%2 ? 4.0 : 2.0));
  return s*h/3.0;
}

//====================================================
// Mass conversions with NFW (supplied)
//====================================================

double HaloMassFunction::concentration_duffy200c(double M200c, double z){
  // Duffy et al. 2008 (MNRAS 390, L64), full sample, M200c in Msun/h
  return 5.71*pow(M200c/2e12, -0.084)*pow(1.0+z, -0.47);
}

// Mass of an NFW profile inside x = r/r_s, in units of 4 pi rho_s r_s^3
static double mu_nfw(double x){ return log(1.0+x) - x/(1.0+x); }

// Find M_out given M_in. The NFW profile is fixed by M200c and c200c(M200c); we iterate
// on M200c until the profile has mass M_in at mean density rhoDelta_in, and then read off
// the mass at mean density rhoDelta_out. Both radii are found by bisection in x = r/r_s.
double HaloMassFunction::convert_mass(double M_in, double rhoDelta_in, double rhoDelta_out, double z, double Ez2) const{
  const double rho200c = 200.0*rho_crit0*Ez2;
  double M200c = M_in, rs = 0, rho_s = 0;
  for(int it = 0; it < 50; it++){
    double c = concentration_duffy200c(M200c, z);
    double r200 = pow(3.0*M200c/(4*M_PI*rho200c), 1.0/3.0);
    rs = r200/c;
    rho_s = M200c/(4*M_PI*rs*rs*rs*mu_nfw(c));
    // mean density inside x is 3 rho_s mu(x)/x^3; find x where it equals rhoDelta_in
    double lo = 1e-3, hi = 1e3;
    for(int j = 0; j < 100; j++){ double m = sqrt(lo*hi); if(3*rho_s*mu_nfw(m)/(m*m*m) > rhoDelta_in) lo = m; else hi = m; }
    double ratio = M_in/(4*M_PI*rho_s*rs*rs*rs*mu_nfw(lo));
    M200c *= ratio;
    if(fabs(ratio-1) < 1e-8) break;
  }
  double lo = 1e-3, hi = 1e3;
  for(int j = 0; j < 100; j++){ double m = sqrt(lo*hi); if(3*rho_s*mu_nfw(m)/(m*m*m) > rhoDelta_out) lo = m; else hi = m; }
  return 4*M_PI*rho_s*rs*rs*rs*mu_nfw(lo);
}

// Physical densities at z: rho_m(z) = rho_crit0 OmegaM (1+z)^3 and rho_crit(z) = rho_crit0 E(z)^2
// Test: M200m = 1e14 Msun/h at z = 0 gives M500c ~ 5e13 Msun/h
double HaloMassFunction::M200m_to_M500c(double M200m, double z) const{
  double a3 = pow(1+z, 3), Ez2 = OmegaM*a3 + (1-OmegaM);
  return convert_mass(M200m, 200.0*rho_crit0*OmegaM*a3, 500.0*rho_crit0*Ez2, z, Ez2);
}
