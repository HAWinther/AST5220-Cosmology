#include "Utils.h"
#include "BackgroundCosmology.h"
#include "RecombinationHistory.h"
#include "Perturbations.h"
#include "PowerSpectrum.h"
#include "Likelihood.h"
#include "HaloMassFunction.h"
#include "Halofit.h"
#include <map>
#include <sstream>

//=========================================================================
// AST5220 main program
//
// Usage:   ./cmb <milestone> [nsteps] [nchains]
//   ./cmb 1          Milestone I   (background + fits to SN, BAO, chronometers)
//   ./cmb 2          Milestone II  (recombination + H0 from the sound horizon)
//   ./cmb 3          Milestone III (perturbations + growth fit)
//   ./cmb 4          Milestone IV  (power spectra + Planck TT)
//   ./cmb 5          Milestone V   (optional: mass function, halofit, cluster fit;
//                    the N-body code is a separate program, see below)
//   nsteps  : number of MCMC steps per chain (default 10000).
//             nsteps = 0 skips all the MCMC fits, so you can develop and test
//             the physics (and make the plots) without waiting for the chains.
//   nchains : number of chains per fit, from different starting points (default 4)
//
// Examples:
//   ./cmb 1 0        solve the background and write the output files, no fits
//   ./cmb 1 500 1    a quick test of the fits: 1 short chain per fit
//   ./cmb 1          the full fits (4 chains x 10000 steps per fit)
//
// The parts marked TODO are yours. Start by implementing the class for the
// milestone you are working on; the fits give nonsense until the functions
// they use return sensible values.
//
// Analyse the chains with:  python3 analyse_chains.py chains/chain_SN_*.txt
//
// How to read the fits below. Every fit is a call
//   run_chains(chi2, p0, sigma0, pmin, pmax, name, paramnames)
// where, for each parameter (in the order given by paramnames):
//   p0     : the starting point of the first chain (a reasonable guess; the
//            other chains start at random points around it)
//   sigma0 : the initial MCMC step size. Choose it close to the error you
//            expect on that parameter: much too small and the chain crawls,
//            much too large and almost every step is rejected. The sampler
//            adapts the steps during burn-in, so this only has to be right
//            within a factor of a few.
//   pmin, pmax : flat priors. The chain never leaves this box. Use them to
//            exclude unphysical values (e.g. OmegaM < 0), and make them wide
//            enough that they do not cut into the posterior.
// The numbers in the calls are such guesses, explained in the comment above
// each call. Change them if your chains do not converge.
//=========================================================================

//=========================================================================
// Fiducial parameters (the ones on the Milestone I page)
//=========================================================================
const double h          = 0.67;     // Hubble parameter H0 / (100 km/s/Mpc)
const double OmegaB     = 0.05;     // baryon density today
const double OmegaCDM   = 0.267;    // cold dark matter density today
const double OmegaK     = 0.0;      // curvature (0 = flat)
const double Neff       = 3.046;    // effective number of massless neutrino species
const double TCMB       = 2.7255;   // CMB temperature today in K
const double Yp         = 0.245;    // primordial helium mass fraction
const double A_s        = 2.1e-9;   // amplitude of the primordial power spectrum
const double n_s        = 0.965;    // spectral index of the primordial power spectrum
const double kpivot_mpc = 0.05;     // pivot scale for A_s and n_s in 1/Mpc

const std::string datadir  = "data/";
const std::string chaindir = "chains/";   // created by the Makefile

int nsteps  = 10000;   // MCMC steps per chain (command-line argument 2; 0 = no fits)
int nchains = 4;       // chains per fit       (command-line argument 3)

//=========================================================================
// Helper: run nchains MCMC chains from random starting points around p0
// (spread by 3 x the initial step size, but kept inside the prior) so that
// you can check convergence (Gelman-Rubin) with analyse_chains.py.
// Chains are written as  chains/chain_<name>_<i>.txt
// If nsteps = 0 the fit is skipped.
//=========================================================================
void run_chains(Chi2Function chi2f, Vector p0, Vector sigma0, Vector pmin, Vector pmax,
    std::string name, std::vector<std::string> paramnames){
  if(nsteps <= 0){
    std::cout << "  skipping the fit " << name << " (nsteps = 0)\n";
    return;
  }
  std::mt19937 gen(42);   // fixed seed: the same starting points every run
  std::normal_distribution<double> nd(0,1);
  for(int ichain = 0; ichain < nchains; ichain++){
    Vector start = p0;
    if(ichain > 0)
      for(size_t i = 0; i < p0.size(); i++)
        start[i] = std::min(std::max(p0[i] + 3.0*sigma0[i]*nd(gen), pmin[i]), pmax[i]);
    std::string outfile = chaindir + "chain_" + name + "_" + std::to_string(ichain) + ".txt";
    // Each chain gets its own random seed (1234, 1235, ...) so the chains are independent
    Vector best = run_mcmc(chi2f, start, sigma0, pmin, pmax, nsteps, outfile, 1234 + ichain, paramnames);
    std::cout << "  best fit:";
    for(size_t i = 0; i < best.size(); i++) std::cout << " " << paramnames[i] << " = " << best[i];
    std::cout << "  chi2 = " << chi2f(best) << "\n";
  }
}

//=========================================================================
// Milestone I
//=========================================================================
void milestone1(){

  // Solve the fiducial background and output it for plotting
  BackgroundCosmology cosmo(h, OmegaB, OmegaCDM, OmegaK, Neff, TCMB);
  cosmo.solve();
  cosmo.info();
  cosmo.output("cosmology.txt");

  // TODO: compute and print the key times (radiation-matter equality,
  // matter-Lambda equality, onset of acceleration, t0, eta0/c)

  //-----------------------------------------------------------------------
  // Read the data (see "The data" on the Milestone I page)
  //-----------------------------------------------------------------------
  SupernovaData sn;       // Pantheon+ supernovae with the full covariance matrix
  sn.read(datadir + "PantheonPlusSH0ES.dat", datadir + "PantheonPlusSH0ES_STAT+SYS.cov");
  BAOData bao;            // DESI DR2 BAO distances (in units of the sound horizon r_d)
  bao.read(datadir + "desi_gaussian_bao_ALL_GCcomb_mean.txt", datadir + "desi_gaussian_bao_ALL_GCcomb_cov.txt");
  ChronometerData cc;     // cosmic chronometers: H(z) from passively evolving galaxies
  cc.read(datadir + "HzTable_MM_BC03.dat");

  // A cosmology from the fit parameters. We keep the baryon fraction
  // OmegaB/OmegaM fixed: at late times only OmegaM = OmegaB + OmegaCDM matters.
  const double fb = OmegaB / (OmegaB + OmegaCDM);
  auto make_cosmology = [&](double h_, double OmegaM_, double OmegaK_){
    BackgroundCosmology c(h_, fb*OmegaM_, (1.0-fb)*OmegaM_, OmegaK_, Neff, TCMB);
    c.solve();
    return c;
  };

  // First test: chi2 at the fiducial cosmology and at a clearly wrong one
  // (OmegaM = 1, no dark energy). The fiducial chi2 should be close to the
  // number of data points; the wrong model should be much worse.
  // r_d = 147 Mpc is the typical size of the sound horizon at the drag epoch
  // (you compute it yourself in Milestone II).
  {
    auto c1 = make_cosmology(h, OmegaB+OmegaCDM, 0.0);
    auto c2 = make_cosmology(h, 1.0, 0.0);
    std::cout << "SN   chi2: fiducial " << sn.chi2(c1) << "  OmegaM=1 " << sn.chi2(c2) << " (" << sn.zHD.size() << " SNe)\n";
    std::cout << "CC   chi2: fiducial " << cc.chi2(c1) << "  OmegaM=1 " << cc.chi2(c2) << " (" << cc.z.size() << " points)\n";
    std::cout << "BAO  chi2: fiducial " << bao.chi2(c1, 147.0) << "  OmegaM=1 " << bao.chi2(c2, 147.0) << " (r_d = 147 Mpc)\n";
  }

  Utils::StartTiming("Milestone I fits");

  // (a) Supernovae alone. Parameters: OmegaM, OmegaK. (h drops out: it is
  //     degenerate with the absolute magnitude M, which is marginalised,
  //     so any value works and we use h = 0.7)
  auto chi2_sn = [&](const Vector &p){
    auto c = make_cosmology(0.7, p[0], p[1]);
    return sn.chi2(c);
  };
  // Start at (OmegaM, OmegaK) = (0.3, 0). Steps 0.02 and 0.05: the errors
  // SNe alone give. Priors: 0 <= OmegaM <= 1 and -1 <= OmegaK <= 1.
  run_chains(chi2_sn, {0.3, 0.0}, {0.02, 0.05}, {0.0, -1.0}, {1.0, 1.0}, "SN", {"OmegaM", "OmegaK"});

  // (b) Uncalibrated BAO alone. Parameters: OmegaM, OmegaK, h*r_d (Mpc).
  //     Only the product h*r_d enters, so we fix h = 0.7 and use r_d = (h r_d)/0.7
  auto chi2_bao = [&](const Vector &p){
    auto c = make_cosmology(0.7, p[0], p[1]);
    return bao.chi2(c, p[2]/0.7);
  };
  // Start at h*r_d = 100 Mpc (0.68 x 147 Mpc). Steps 0.01, 0.03 and 1 Mpc:
  // BAO alone measure OmegaM and h*r_d to a few percent. The prior 80-120 Mpc on h*r_d
  // is far wider than the posterior.
  run_chains(chi2_bao, {0.3, 0.0, 100.0}, {0.01, 0.03, 1.0}, {0.0, -1.0, 80.0}, {1.0, 1.0, 120.0}, "BAO", {"OmegaM", "OmegaK", "hrd"});

  // (c) Chronometers alone. Parameters: h, OmegaM, OmegaK
  auto chi2_cc = [&](const Vector &p){
    auto c = make_cosmology(p[0], p[1], p[2]);
    return cc.chi2(c);
  };
  // The chronometer errors are large (often 10% or more per point), so the
  // steps are large too: 0.03 in h, 0.05 in OmegaM and 0.2 in OmegaK.
  // Prior 0.5 <= h <= 1.0.
  run_chains(chi2_cc, {0.7, 0.3, 0.0}, {0.03, 0.05, 0.2}, {0.5, 0.0, -1.0}, {1.0, 1.0, 1.0}, "CC", {"h", "OmegaM", "OmegaK"});

  // (d) All three combined. Parameters: h, OmegaM, OmegaK, h*r_d
  auto chi2_all = [&](const Vector &p){
    auto c = make_cosmology(p[0], p[1], p[2]);
    return sn.chi2(c) + bao.chi2(c, p[3]/p[0]) + cc.chi2(c);   // r_d = (h r_d)/h
  };
  // Same starting point and priors as above. The steps are smaller because
  // the combination constrains every parameter much better than each data
  // set alone.
  run_chains(chi2_all, {0.7, 0.3, 0.0, 100.0}, {0.02, 0.01, 0.02, 1.0}, {0.5, 0.0, -1.0, 80.0}, {1.0, 1.0, 1.0, 120.0},
      "SN_BAO_CC", {"h", "OmegaM", "OmegaK", "hrd"});

  Utils::EndTiming("Milestone I fits");

  //-----------------------------------------------------------------------
  // TODO: your assigned model. Add its parameter(s) to BackgroundCosmology
  // (only H(x) and the derivatives of Hp change), check that it reduces to
  // LCDM for the right parameter values, and fit it to the combined data
  // exactly as in (d) with the extra parameter(s) added to the vectors.
  // Compare chi2_min, AIC and BIC with (d).
  //-----------------------------------------------------------------------
}

//=========================================================================
// Milestone II
//=========================================================================
void milestone2(){

  BackgroundCosmology cosmo(h, OmegaB, OmegaCDM, OmegaK, Neff, TCMB);
  cosmo.solve();

  // Solve the recombination history
  RecombinationHistory rec(&cosmo, Yp);
  rec.solve();
  rec.info();
  rec.output("recombination.txt");

  // Derived numbers (compare with the table on the Milestone II page)
  const double Mpc = Constants.Mpc;
  std::cout << "z_star       = " << exp(-rec.get_x_star()) - 1.0 << "\n";   // last scattering (peak of the visibility function)
  std::cout << "z_drag       = " << exp(-rec.get_x_drag()) - 1.0 << "\n";   // baryons released from the photons
  std::cout << "r_s(z_star)  = " << rec.get_rs_star()/Mpc << " Mpc\n";      // sound horizon at last scattering
  std::cout << "r_d          = " << rec.get_rd()/Mpc << " Mpc\n";           // sound horizon at the drag epoch (BAO scale)
  std::cout << "100 theta*   = " << 100.0*rec.get_theta_star() << "\n";     // angular size of r_s at last scattering

  // TODO: the sensitivity study: change omega_b, omega_c, Neff and Yp one at a
  // time and tabulate the percentage changes of the numbers above

  //-----------------------------------------------------------------------
  // Measuring H0 with the sound horizon. Flat LCDM, parameters h, omega_b, omega_c
  // (omega = Omega h^2, the physical densities that recombination depends on)
  //-----------------------------------------------------------------------
  BAOData bao;
  bao.read(datadir + "desi_gaussian_bao_ALL_GCcomb_mean.txt", datadir + "desi_gaussian_bao_ALL_GCcomb_cov.txt");
  SupernovaData sn;
  sn.read(datadir + "PantheonPlusSH0ES.dat", datadir + "PantheonPlusSH0ES_STAT+SYS.cov");

  // Gaussian priors (measured value and 1 sigma error) that we add to chi2:
  const double theta_obs = 1.04110e-2, theta_err = 0.00031e-2;   // Planck 2018: 100 theta* = 1.04110 +- 0.00031
  const double wb_bbn    = 0.02218,    wb_err    = 0.00055;      // BBN (deuterium abundance) prior on omega_b

  // chi2 = BAO (with r_d from your code) + BBN, optionally + theta* and + SN
  auto chi2_H0 = [&](const Vector &p, bool use_theta, bool use_sn){
    double h_ = p[0], wb = p[1], wc = p[2];
    BackgroundCosmology c(h_, wb/(h_*h_), wc/(h_*h_), 0.0, Neff, TCMB);
    c.solve();
    RecombinationHistory r(&c, Yp);
    r.solve();
    double chi2 = bao.chi2(c, r.get_rd()/Mpc) + pow((wb - wb_bbn)/wb_err, 2);
    if(use_theta) chi2 += pow((r.get_theta_star() - theta_obs)/theta_err, 2);
    if(use_sn)    chi2 += sn.chi2(c);
    return chi2;
  };

  // Every step of the chain solves the background and recombination again,
  // so check how long one evaluation takes before choosing nsteps
  Utils::StartTiming("one chi2 evaluation");
  chi2_H0({0.68, 0.0222, 0.12}, true, true);
  Utils::EndTiming("one chi2 evaluation");

  // Start near the Planck values (h, omega_b, omega_c) = (0.68, 0.0222, 0.118).
  // Steps 0.005, 0.0005 and 0.002: roughly the errors from BAO + BBN.
  // Priors are wide: 0.5-0.9 in h, 0.015-0.03 in omega_b, 0.05-0.2 in omega_c.
  Vector p0{0.68, 0.0222, 0.118}, s0{0.005, 0.0005, 0.002}, lo{0.5, 0.015, 0.05}, hi{0.9, 0.03, 0.2};
  std::vector<std::string> names{"h", "omegab", "omegac"};
  run_chains([&](const Vector &p){ return chi2_H0(p, false, false); }, p0, s0, lo, hi, "BAO_BBN", names);
  run_chains([&](const Vector &p){ return chi2_H0(p, true,  false); }, p0, s0, lo, hi, "BAO_BBN_theta", names);
  run_chains([&](const Vector &p){ return chi2_H0(p, true,  true ); }, p0, s0, lo, hi, "BAO_BBN_theta_SN", names);

  // TODO: your recombination variant: make it a parameter of RecombinationHistory,
  // add it as a fourth parameter above and redo the "BAO_BBN_theta_SN" fit
}

//=========================================================================
// Milestone III
//=========================================================================
void milestone3(){

  BackgroundCosmology cosmo(h, OmegaB, OmegaCDM, OmegaK, Neff, TCMB);
  cosmo.solve();
  RecombinationHistory rec(&cosmo, Yp);
  rec.solve();

  // Solve the perturbations
  Perturbations pert(&cosmo, &rec);
  pert.solve();
  pert.info();

  // Output perturbation quantities for a few k-values (in 1/Mpc; choose your
  // own: a large scale, an intermediate scale and a small scale, see the page)
  for(double k : {0.001, 0.01, 0.1})
    pert.output(k / Constants.Mpc, "perturbations_k" + std::to_string(k) + ".txt");

  // (Theta0 + Psi) at last scattering as a function of k, for the plot with the
  // analytical approximation (see "The acoustic oscillations" on the page).
  // k from 0.001 to 0.3 / Mpc covers the first five or six acoustic peaks.
  {
    const double x_star = rec.get_x_star();
    std::ofstream fp("theta0_plus_psi_zstar.txt");
    fp << "# k (1/Mpc)   Theta0+Psi at x_star   Psi at x_star\n";
    for(double k : Utils::linspace(0.001, 0.3, 1000)){
      double kSI = k / Constants.Mpc;
      fp << k << " " << pert.get_Theta(x_star, kSI, 0) + pert.get_Psi(x_star, kSI) << " " << pert.get_Psi(x_star, kSI) << "\n";
    }
  }

  //-----------------------------------------------------------------------
  // Fitting the growth of structure: f sigma8(z) = f(z) sigma8 D(z)/D(0)
  //-----------------------------------------------------------------------
  FSigma8Data fs8;   // six f sigma8 measurements from SDSS DR16 (redshift-space distortions)
  fs8.read(datadir + "fsigma8_sdss_dr16.txt");

  // TODO: return f sigma8 at redshift z for flat LCDM with OmegaM and sigma8 (today).
  // Solve the growth equation  delta'' + (2 + H'/H) delta' = 3/2 OmegaM(x) delta,
  // but first check it against f = dln(delta_cdm)/dx from your perturbations
  auto fsigma8_model = [&](double z, double OmegaM, double sigma8) -> double {
    (void)z; (void)OmegaM; (void)sigma8;
    return 0.0;
  };

  auto chi2_growth = [&](const Vector &p){
    Vector model(fs8.z.size());
    for(size_t i = 0; i < model.size(); i++) model[i] = fsigma8_model(fs8.z[i], p[0], p[1]);
    return fs8.chi2(model);
  };
  // Start at (OmegaM, sigma8) = (0.3, 0.8). Steps 0.05 in both: six data
  // points with errors of roughly 10% constrain them only to about 0.05-0.1.
  // Priors 0.05-1 in OmegaM and 0.3-1.5 in sigma8.
  run_chains(chi2_growth, {0.3, 0.8}, {0.05, 0.05}, {0.05, 0.3}, {1.0, 1.5}, "fsigma8", {"OmegaM", "sigma8"});

  // TODO: the growth index fit (f = OmegaM(x)^gamma) and S8 = sigma8 (OmegaM/0.3)^0.5
}

//=========================================================================
// Milestone IV
//=========================================================================
void milestone4(){

  BackgroundCosmology cosmo(h, OmegaB, OmegaCDM, OmegaK, Neff, TCMB);
  cosmo.solve();
  RecombinationHistory rec(&cosmo, Yp);
  rec.solve();
  Perturbations pert(&cosmo, &rec);
  pert.solve();

  PowerSpectrum power(&cosmo, &rec, &pert, A_s, n_s, kpivot_mpc);
  power.solve();
  power.output("cells.txt");
  // sigma8: rms density fluctuation in spheres of radius 8 Mpc/h (the radius is passed in Mpc)
  std::cout << "sigma8 = " << power.get_sigma_R(0.0, 8.0/h) << "\n";

  //-----------------------------------------------------------------------
  // Compare with Planck TT (the 65 bins with 30 <= ell <= 2000), with and without lensing.
  // Below ell = 30 the Planck likelihood is not Gaussian, and above 2000
  // foregrounds matter, so we use only this range.
  //-----------------------------------------------------------------------
  PlanckTTData planck;
  planck.read(datadir + "COM_PowerSpect_CMB-TT-binned_R3.01.txt", datadir + "lensing_ratio_planck2018.txt");

  // Unlensed model D_ell = ell(ell+1) C_ell / 2pi in muK^2 (C_ell is dimensionless,
  // so we multiply by T_CMB^2 with T_CMB in muK)
  auto Dl_model = [&](double ell){
    double T = TCMB * 1e6;
    return ell*(ell+1.0)/(2.0*M_PI) * T*T * power.get_cell_TT(ell);
  };
  // The lensing ratio (lensed/unlensed D_ell from CAMB) smooths the peaks by a few percent
  planck.use_lensing = false;
  std::cout << "Planck TT chi2 (unlensed model): " << planck.chi2(planck.model_at_bins(Dl_model)) << " for " << planck.ell.size() << " bins\n";
  planck.use_lensing = true;
  std::cout << "Planck TT chi2 (lensed model):   " << planck.chi2(planck.model_at_bins(Dl_model)) << " for " << planck.ell.size() << " bins\n";

  //-----------------------------------------------------------------------
  // TODO: the Fisher forecast and the Gauss-Newton fit (see the page).
  // Parameters: h, omega_b, omega_c, lnA = ln(10^10 A_s e^{-2 tau}), n_s
  // (TT only measures the combination A_s e^{-2 tau}, so we fit that)
  //
  // Outline:
  //  1. A function that, for given (h, omega_b, omega_c), solves the background,
  //     recombination, perturbations and line-of-sight integrals and returns a
  //     PowerSpectrum object (allocate with new: the objects hold pointers to each other)
  //  2. For a PowerSpectrum object and (lnA, n_s): call
  //     compute_cells_from_transfer(1e-10*exp(lnA)*exp(2*tau), n_s) and return
  //     planck.model_at_bins(...)
  //  3. Derivatives dD_b/dp_i: two-sided differences for h, omega_b, omega_c (2 runs each);
  //     dD_b/dlnA = D_b; n_s from the stored transfer functions (no new runs)
  //  4. F_ij = sum_b dD_b/dp_i dD_b/dp_j / err_b^2,  g_i = sum_b dD_b/dp_i (D_b^data - D_b)/err_b^2
  //     Solve F dp = g (e.g. gsl_linalg_cholesky_solve), update p, repeat 3-5 times
  //  5. Errors: sqrt of the diagonal of F^{-1} at the best fit
  //  If nsteps = 0, skip the fit here too (check the global variable nsteps)
  //-----------------------------------------------------------------------
}

//=========================================================================
// Milestone V (optional): non-linear structure formation
//
//   ./cmb 5        linear P(k) -> mass functions, halofit, cluster fit
//   ./cmb 5 0      the same without the cluster fit (it reruns your Boltzmann
//                  code for 8 values of OmegaM, which takes a while)
// Then run the N-body simulation (needs FFTW, see the Milestone V page):
//   make nbody
//   ./nbody pk_lin_z0.txt output 500 256 512 100 1
//
// IMPORTANT: halos and halofit need P(k) on much smaller scales than the CMB.
// Increase k_max in Utils.h to about 30/Mpc (k_max = 30.0 / Mpc) before you run
// this milestone; beyond your k_max the code below extrapolates P(k) with a
// power law, which is fine for k up to a few times k_max.
//
// Units in this milestone (as in all of large-scale structure): k in h/Mpc,
// P(k) in (Mpc/h)^3, masses in Msun/h. Your PowerSpectrum class uses 1/Mpc and
// Mpc^3, so we convert: P_h(k_h) = h^3 P(k = k_h h).
//=========================================================================

// The linear P(k, z=0) in h-units as a table, with log-log interpolation
struct LinearPk {
  Vector lnk, lnP;
  double OmegaM = 0, sigma8 = 0;
  // Growth factor D(z)/D(0) at a few redshifts, from sigma8(z)/sigma8(0) of your code
  std::map<double,double> D;
  double operator()(double k) const {
    double l = log(k); int n = lnk.size();
    if(l <= lnk[0]) return exp(lnP[0] + (l - lnk[0]));                     // P ~ k^1 on large scales
    if(l >= lnk[n-1]) return exp(lnP[n-1] + (lnP[n-1]-lnP[n-2])/(lnk[n-1]-lnk[n-2])*(l - lnk[n-1]));  // power law
    int i = std::upper_bound(lnk.begin(), lnk.end(), l) - lnk.begin() - 1;
    double t = (l - lnk[i])/(lnk[i+1]-lnk[i]);
    return exp(lnP[i]*(1-t) + lnP[i+1]*t);
  }
};

// Run your whole pipeline (background, recombination, perturbations, P(k)) for flat
// LCDM with matter density OmegaM_target, at fixed h and Omega_b h^2 (we change only
// the CDM density). If filename is not empty the table is written to it, with OmegaM and
// sigma8 in the header (./nbody reads OmegaM from there).
LinearPk compute_linear_pk(double OmegaM_target, std::string filename){
  const double OmegaCDM_ = OmegaM_target - OmegaB;
  BackgroundCosmology c(h, OmegaB, OmegaCDM_, 0.0, Neff, TCMB);
  c.solve();
  RecombinationHistory r(&c, Yp);
  r.solve();
  Perturbations pt(&c, &r);
  pt.solve();
  PowerSpectrum ps(&c, &r, &pt, A_s, n_s, kpivot_mpc);
  // We only need P(k), not the C_ell's, so we do not call ps.solve() here. If your
  // get_matter_power_spectrum needs something computed in solve(), call it.

  LinearPk P;
  P.OmegaM = c.get_OmegaB() + c.get_OmegaCDM();   // add get_OmegaMnu() if you have massive neutrinos
  P.sigma8 = ps.get_sigma_R(0.0, 8.0/h);
  for(double z : {0.0, 0.055, 0.5, 1.0, 2.0}) P.D[z] = ps.get_sigma_R(-log(1.0+z), 8.0/h)/P.sigma8;
  // 500 points from k = 1e-4 h/Mpc to just below your k_max
  const double kmin_h = 1e-4, kmax_h = 0.98*Constants.k_max*Constants.Mpc/h;
  std::ofstream fp;
  if(filename != ""){
    fp.open(filename);
    fp << "# k [h/Mpc]  P_lin(k, z=0) [(Mpc/h)^3]   OmegaM = " << P.OmegaM << "  sigma8 = " << P.sigma8 << "\n";
  }
  for(int i = 0; i < 500; i++){
    double kh = exp(log(kmin_h) + (log(kmax_h) - log(kmin_h))*i/499.0);
    double Ph = ps.get_matter_power_spectrum(0.0, kh*h)*h*h*h;
    P.lnk.push_back(log(kh)); P.lnP.push_back(log(Ph));
    if(filename != "") fp << kh << " " << Ph << "\n";
  }
  std::cout << "OmegaM = " << P.OmegaM << "  sigma8 = " << P.sigma8 << "\n";
  return P;
}

void milestone5(){

  //-----------------------------------------------------------------------
  // 1. The linear P(k) of the fiducial cosmology (also the input to ./nbody)
  //-----------------------------------------------------------------------
  LinearPk P = compute_linear_pk(OmegaB + OmegaCDM, "pk_lin_z0.txt");
  auto Pk0 = [&](double k){ return P(k); };

  //-----------------------------------------------------------------------
  // 2. sigma(M) and the PS and ST mass functions at z = 0, 0.5 and 1
  //-----------------------------------------------------------------------
  HaloMassFunction hmf(Pk0, P.OmegaM);
  std::cout << "sigma(R = 8 Mpc/h) = " << hmf.sigma_R_integral(8.0) << "  (should equal sigma8 = " << P.sigma8 << ")\n";
  {
    std::ofstream fm("massfunction_theory.txt");
    fm << "# M [Msun/h]  sigma(M)  dlnsigma/dlnM  then for z = 0, 0.5, 1: dn/dlnM_PS dn/dlnM_ST [(h/Mpc)^3]\n";
    for(int i = 0; i <= 80; i++){
      double M = pow(10, 11 + 5.0*i/80.0);   // 10^11 - 10^16 Msun/h
      fm << M << " " << hmf.sigma_of_M(M) << " " << hmf.dlnsigma_dlnM(M);
      for(double z : {0.0, 0.5, 1.0}) fm << " " << hmf.dndlnM(M, P.D[z], "PS") << " " << hmf.dndlnM(M, P.D[z], "ST");
      fm << "\n";
    }
  }

  //-----------------------------------------------------------------------
  // 3. Halofit: the non-linear P(k) at z = 0, 0.5, 1, 2 (compare with the simulation)
  //-----------------------------------------------------------------------
  {
    Halofit hf(Pk0, P.OmegaM);
    std::vector<double> zs = {0.0, 0.5, 1.0, 2.0};
    std::vector<Vector> cols(zs.size());
    for(size_t iz = 0; iz < zs.size(); iz++){
      hf.set_redshift(zs[iz], P.D[zs[iz]]);
      std::cout << "halofit z = " << zs[iz] << ": k_sigma = " << hf.k_sigma() << " h/Mpc, n_eff = " << hf.neff() << ", C = " << hf.curvature() << "\n";
      for(int i = 0; i < 200; i++){
        double k = pow(10, -3 + 4.0*i/199.0);   // 0.001 - 10 h/Mpc
        cols[iz].push_back(pow(P.D[zs[iz]], 2)*P(k));
        cols[iz].push_back(hf.P_nonlinear(k));
      }
    }
    std::ofstream fh("pk_halofit.txt");
    fh << "# k [h/Mpc]  then for z = 0, 0.5, 1, 2: P_lin P_halofit [(Mpc/h)^3]\n";
    for(int i = 0; i < 200; i++){
      fh << pow(10, -3 + 4.0*i/199.0);
      for(auto &c : cols) fh << " " << c[2*i] << " " << c[2*i+1];
      fh << "\n";
    }
  }

  //-----------------------------------------------------------------------
  // 4. Fit OmegaM and sigma8 to the CCCP low-z cluster counts
  //
  // Data: 49 X-ray clusters with masses M500c (the mass inside the radius where the mean
  // density is 500 times the critical density), and V(M), the volume in which a cluster
  // of mass M would have been detected (see the header of the data files).
  //
  // Model: the expected number of clusters in a mass bin is
  //    mu = int_bin dn/dlnM500(M, z_eff) V(M) dlnM500
  // We take the ST mass function as dn/dlnM200m (FoF halos with b = 0.2 are close to M200m)
  // and convert to M500c with an NFW profile: dn/dlnM500 = dn/dlnM200m * dlnM200m/dlnM500.
  //
  // Likelihood: the counts are Poisson, -2 ln L = 2 sum_bins (mu - N ln mu) + const.
  // We map it on a grid in (OmegaM, sigma8). sigma8 only rescales P(k), so for each
  // OmegaM we solve the Boltzmann code once and rescale sigma(M) for each sigma8.
  //-----------------------------------------------------------------------
  if(nsteps <= 0){
    std::cout << "Skipping the cluster fit (nsteps = 0)\n";
    return;
  }

  // Read the clusters (masses in units of 1e14 Msun/h) and the volume table
  Vector Mobs, VM, VV;
  {
    std::ifstream fp(datadir + "cccp_lowz_clusters.txt"); std::string line;
    if(!fp) throw std::runtime_error("cannot open " + datadir + "cccp_lowz_clusters.txt");
    while(std::getline(fp, line)){ if(line[0] == '#') continue; std::istringstream ss(line); double z, M; ss >> z >> M; Mobs.push_back(M*1e14); }
    std::ifstream fv(datadir + "cccp_lowz_volume.txt");
    while(std::getline(fv, line)){ if(line[0] == '#') continue; std::istringstream ss(line); double M, V; ss >> M >> V; VM.push_back(log(M)); VV.push_back(log(V)); }
  }
  Spline lnV_of_lnM(VM, VV, "lnV(lnM)");

  // z_eff: we evaluate the mass function at the median redshift of the sample, 0.055,
  // instead of integrating over z (D changes by less than 3% over 0 < z < 0.1)
  const double z_eff = 0.055;
  // Bins of 0.1 dex in M500 from 1e14 to 10^15.4 Msun/h (all 49 clusters are inside)
  Vector edges; for(int i = 0; i <= 14; i++) edges.push_back(pow(10, 14.0 + 0.1*i));
  std::vector<int> Nobs(edges.size()-1, 0);
  for(double M : Mobs) for(size_t i = 0; i+1 < edges.size(); i++) if(M >= edges[i] && M < edges[i+1]) Nobs[i]++;

  std::ofstream out("cluster_fit.txt");
  out << "# OmegaM  sigma8  -2lnL (Poisson, up to a constant)\n";
  double best = 1e100, best_Om = 0, best_s8 = 0;
  Vector best_mu;   // expected counts per bin at the best fit
  // 8 values of OmegaM: each needs a full run of your Boltzmann code
  for(double Om_target : {0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50}){
    LinearPk Pom = compute_linear_pk(Om_target, "");
    HaloMassFunction hm([&](double k){ return Pom(k); }, Pom.OmegaM);
    // Tabulate M500c(M200m) once (it does not depend on sigma8)
    const int ng = 200;
    Vector lnM200(ng), lnM500(ng);
    for(int i = 0; i < ng; i++){
      lnM200[i] = log(1e13) + (log(3e16) - log(1e13))*i/(ng-1.0);
      lnM500[i] = log(hm.M200m_to_M500c(exp(lnM200[i]), z_eff));
    }
    // sigma8 from 0.5 to 1.1 in steps of 0.005
    for(double s8 = 0.50; s8 <= 1.10001; s8 += 0.005){
      // Rescaling P(k) by (s8/sigma8)^2 = rescaling D by s8/sigma8
      double D = Pom.D[z_eff]*s8/Pom.sigma8;
      Vector ln_n(ng);
      for(int i = 0; i < ng; i++){
        int a = std::max(i-1, 0), b = std::min(i+1, ng-1);
        double jac = (lnM200[b] - lnM200[a])/(lnM500[b] - lnM500[a]);   // dlnM200m/dlnM500c
        ln_n[i] = log(hm.dndlnM(exp(lnM200[i]), D, "ST")*jac);
      }
      Spline ln_n_of_lnM500(lnM500, ln_n, "ln n(lnM500)");
      double m2lnL = 0;
      Vector mus;
      for(size_t i = 0; i+1 < edges.size(); i++){
        // mu = int dn/dlnM V dlnM over the bin (Simpson's rule, 20 intervals)
        int n = 20; double a = log(edges[i]), b = log(edges[i+1]), hh = (b-a)/n, mu = 0;
        for(int j = 0; j <= n; j++){
          double l = a + j*hh;
          mu += exp(ln_n_of_lnM500(l) + lnV_of_lnM(l))*((j == 0 || j == n) ? 1 : (j%2 ? 4 : 2));
        }
        mu *= hh/3;
        mus.push_back(mu);
        m2lnL += 2*(mu - Nobs[i]*log(mu));
      }
      out << Pom.OmegaM << " " << s8 << " " << m2lnL << "\n";
      if(m2lnL < best){ best = m2lnL; best_Om = Pom.OmegaM; best_s8 = s8; best_mu = mus; }
    }
  }
  std::ofstream fb("cluster_bestfit_counts.txt");
  fb << "# M500 bin centre [Msun/h]  expected counts at the best fit  observed counts\n";
  for(size_t i = 0; i+1 < edges.size(); i++) fb << sqrt(edges[i]*edges[i+1]) << " " << best_mu[i] << " " << Nobs[i] << "\n";
  std::cout << "Cluster fit: best OmegaM = " << best_Om << ", sigma8 = " << best_s8 << ", -2lnL = " << best << "\n";
  // The 1 and 2 sigma contours are where -2lnL - min = 2.30 and 6.18 (2 parameters)

  // TODO: plot the contours, fit sigma8 (OmegaM/0.25)^q along the ridge, and compare
  // with your Milestone IV Planck values (see the page)
}

//=========================================================================

int main(int argc, char **argv){
  Utils::StartTiming("Everything");

  int milestone = argc > 1 ? atoi(argv[1]) : 1;
  if(argc > 2) nsteps  = atoi(argv[2]);
  if(argc > 3) nchains = atoi(argv[3]);
  if(nsteps <= 0) std::cout << "nsteps = 0: the fits are skipped\n";

  if(milestone == 1) milestone1();
  else if(milestone == 2) milestone2();
  else if(milestone == 3) milestone3();
  else if(milestone == 4) milestone4();
  else if(milestone == 5) milestone5();
  else std::cout << "Usage: ./cmb <milestone 1-5> [nsteps] [nchains]   (nsteps = 0: no fits)\n";

  Utils::EndTiming("Everything");
}
