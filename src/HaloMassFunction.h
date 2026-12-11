#ifndef _HALOMASSFUNCTION_HEADER
#define _HALOMASSFUNCTION_HEADER
#include <functional>
#include <string>
#include "Spline.h"

//====================================================================================
// Milestone V: the halo mass function from linear theory.
//
// Given the LINEAR matter power spectrum today, P(k, z=0), this class computes
//   sigma(M)        : rms of the linear density field smoothed with a top-hat that
//                     contains the mass M, i.e. radius R(M) = (3M/(4 pi rho_m))^(1/3)
//   dn/dlnM(M, z)   : number density of halos per ln M, for Press-Schechter ("PS")
//                     and Sheth-Tormen ("ST")
// and converts halo masses between overdensity definitions with an NFW profile
// (needed to compare with X-ray clusters, whose masses are M500c).
//
// Units in this class (the usual ones in large-scale structure):
//   k in h/Mpc, P(k) in (Mpc/h)^3, R in Mpc/h, M in Msun/h, n in (h/Mpc)^3
// The linear P(k) is passed as a function (e.g. a lambda calling your PowerSpectrum
// class with the units converted), so this class does not depend on the rest of the code.
//
// Growth: the redshift dependence enters only through D = D(z)/D(0), since the linear
// field grows as sigma(M, z) = D sigma(M, 0).
//====================================================================================
class HaloMassFunction{
  public:
    using PkFunc = std::function<double(double)>;   // linear P(k) at z = 0

    // Critical density today, rho_crit = 3 H0^2 / (8 pi G), in (Msun/h)/(Mpc/h)^3.
    // The mean matter density today is rho_m = rho_crit0 * OmegaM.
    static constexpr double rho_crit0 = 2.77536627e11;
    // Spherical collapse: a top-hat overdensity collapses when its LINEARLY extrapolated
    // density contrast reaches delta_c = 3/20 (12 pi)^(2/3) = 1.686 (Einstein-de Sitter;
    // the dependence on OmegaM in LCDM is below 1% and we ignore it)
    static constexpr double delta_c   = 1.686;

    // kmin, kmax (h/Mpc): integration range for sigma(R). It must cover the scales
    // that contribute for the masses you use (kmax ~ 100 h/Mpc is plenty for M > 1e8 Msun/h)
    HaloMassFunction(PkFunc Pk0, double OmegaM, double kmin = 1e-5, double kmax = 100.0);

    double rho_mean() const { return rho_crit0*OmegaM; }
    double R_of_M(double M) const;                     // Lagrangian radius (Mpc/h)
    double sigma_R_integral(double R) const;           // sigma(R) at z = 0 from the integral
    double sigma_of_M(double M) const;                 // sigma(M) at z = 0 from the spline
    double dlnsigma_dlnM(double M) const;              // from the derivative of the spline
    static double f_PS(double nu);                     // multiplicity functions, nu = delta_c / sigma
    static double f_ST(double nu);
    // dn/dlnM in (h/Mpc)^3 for D = D(z)/D(0) and model = "PS" or "ST"
    double dndlnM(double M, double D, const std::string &model) const;
    // Cumulative number density of halos more massive than M
    double n_greater(double M, double D, const std::string &model, double Mmax = 1e17) const;

    //--------------------------------------------------------------------------------
    // Mass definitions (supplied, you do not need to change these).
    // M_Delta is the mass inside the radius where the MEAN enclosed density is Delta
    // times a reference density: 200 rho_m (close to FoF with b = 0.2) or 500 rho_crit
    // (used for X-ray clusters). With an NFW profile and a concentration c(M) we can
    // convert one to the other.
    //--------------------------------------------------------------------------------
    // Duffy et al. (2008) concentration-mass relation for M200c (in Msun/h)
    static double concentration_duffy200c(double M200c, double z);
    // Convert M_in, defined by mean enclosed density rhoDelta_in, to the mass at mean
    // enclosed density rhoDelta_out. Densities in (Msun/h)/(Mpc/h)^3 (physical, at redshift z),
    // Ez2 = (H(z)/H0)^2
    double convert_mass(double M_in, double rhoDelta_in, double rhoDelta_out, double z, double Ez2) const;
    // FoF/M200m -> M500c at redshift z for flat LCDM
    double M200m_to_M500c(double M200m, double z) const;

  private:
    PkFunc Pk0;
    double OmegaM, kmin, kmax;
    Spline lnsigma_of_lnM;   // ln sigma(ln M) at z = 0
};
#endif
