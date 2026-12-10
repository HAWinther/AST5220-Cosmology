#include "Utils.h"
#include "BackgroundCosmology.h"
#include "RecombinationHistory.h"
#include "Perturbations.h"
#include "PowerSpectrum.h"
#include "Likelihood.h"

//=========================================================================
// AST5220 main program
//
// Usage:   ./cmb <milestone> [nsteps] [nchains]
//   ./cmb 1          Milestone I   (background + fits to SN, BAO, chronometers)
//   ./cmb 2          Milestone II  (recombination + H0 from the sound horizon)
//   ./cmb 3          Milestone III (perturbations + growth fit)
//   ./cmb 4          Milestone IV  (power spectra + Planck TT)
//   nsteps  : number of MCMC steps per chain (default 10000)
//   nchains : number of chains per fit, from different starting points (default 4)
//
// The parts marked TODO are yours. Start by implementing the class for the
// milestone you are working on; the fits give nonsense until the functions
// they use return sensible values. Run with few steps (e.g. ./cmb 1 500 1)
// while you are testing.
//
// Analyse the chains with:  python3 analyse_chains.py chains/chain_SN_*.txt
//=========================================================================

//=========================================================================
// Fiducial parameters (the ones on the Milestone I page)
//=========================================================================
const double h          = 0.67;
const double OmegaB     = 0.05;
const double OmegaCDM   = 0.267;
const double OmegaK     = 0.0;
const double Neff       = 3.046;
const double TCMB       = 2.7255;
const double Yp         = 0.245;
const double A_s        = 2.1e-9;
const double n_s        = 0.965;
const double kpivot_mpc = 0.05;

const std::string datadir  = "data/";
const std::string chaindir = "chains/";   // created by the Makefile

int nsteps  = 10000;
int nchains = 4;

//=========================================================================
// Helper: run nchains MCMC chains from random starting points around p0
// (spread by 3 x the initial step size) so that you can check convergence
// (Gelman-Rubin) with analyse_chains.py. Chains are written as
//   chains/chain_<name>_<i>.txt
//=========================================================================
void run_chains(Chi2Function chi2f, Vector p0, Vector sigma0, Vector pmin, Vector pmax,
    std::string name, std::vector<std::string> paramnames){
  std::mt19937 gen(42);
  std::normal_distribution<double> nd(0,1);
  for(int ichain = 0; ichain < nchains; ichain++){
    Vector start = p0;
    if(ichain > 0)
      for(size_t i = 0; i < p0.size(); i++)
        start[i] = std::min(std::max(p0[i] + 3.0*sigma0[i]*nd(gen), pmin[i]), pmax[i]);
    std::string outfile = chaindir + "chain_" + name + "_" + std::to_string(ichain) + ".txt";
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
  SupernovaData sn;
  sn.read(datadir + "PantheonPlusSH0ES.dat", datadir + "PantheonPlusSH0ES_STAT+SYS.cov");
  BAOData bao;
  bao.read(datadir + "desi_gaussian_bao_ALL_GCcomb_mean.txt", datadir + "desi_gaussian_bao_ALL_GCcomb_cov.txt");
  ChronometerData cc;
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
  {
    auto c1 = make_cosmology(h, OmegaB+OmegaCDM, 0.0);
    auto c2 = make_cosmology(h, 1.0, 0.0);
    std::cout << "SN   chi2: fiducial " << sn.chi2(c1) << "  OmegaM=1 " << sn.chi2(c2) << " (" << sn.zHD.size() << " SNe)\n";
    std::cout << "CC   chi2: fiducial " << cc.chi2(c1) << "  OmegaM=1 " << cc.chi2(c2) << " (" << cc.z.size() << " points)\n";
    std::cout << "BAO  chi2: fiducial " << bao.chi2(c1, 147.0) << "  OmegaM=1 " << bao.chi2(c2, 147.0) << " (r_d = 147 Mpc)\n";
  }

  Utils::StartTiming("Milestone I fits");

  // (a) Supernovae alone. Parameters: OmegaM, OmegaK. (h drops out: it is
  //     degenerate with the absolute magnitude M, which is marginalised)
  auto chi2_sn = [&](const Vector &p){
    auto c = make_cosmology(0.7, p[0], p[1]);
    return sn.chi2(c);
  };
  run_chains(chi2_sn, {0.3, 0.0}, {0.02, 0.05}, {0.0, -1.0}, {1.0, 1.0}, "SN", {"OmegaM", "OmegaK"});

  // (b) Uncalibrated BAO alone. Parameters: OmegaM, OmegaK, h*r_d (Mpc).
  //     Only the product h*r_d enters, so we fix h = 0.7 and use r_d = (h r_d)/0.7
  auto chi2_bao = [&](const Vector &p){
    auto c = make_cosmology(0.7, p[0], p[1]);
    return bao.chi2(c, p[2]/0.7);
  };
  run_chains(chi2_bao, {0.3, 0.0, 100.0}, {0.01, 0.03, 1.0}, {0.0, -1.0, 80.0}, {1.0, 1.0, 120.0}, "BAO", {"OmegaM", "OmegaK", "hrd"});

  // (c) Chronometers alone. Parameters: h, OmegaM, OmegaK
  auto chi2_cc = [&](const Vector &p){
    auto c = make_cosmology(p[0], p[1], p[2]);
    return cc.chi2(c);
  };
  run_chains(chi2_cc, {0.7, 0.3, 0.0}, {0.03, 0.05, 0.2}, {0.5, 0.0, -1.0}, {1.0, 1.0, 1.0}, "CC", {"h", "OmegaM", "OmegaK"});

  // (d) All three combined. Parameters: h, OmegaM, OmegaK, h*r_d
  auto chi2_all = [&](const Vector &p){
    auto c = make_cosmology(p[0], p[1], p[2]);
    return sn.chi2(c) + bao.chi2(c, p[3]/p[0]) + cc.chi2(c);
  };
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
  std::cout << "z_star       = " << exp(-rec.get_x_star()) - 1.0 << "\n";
  std::cout << "z_drag       = " << exp(-rec.get_x_drag()) - 1.0 << "\n";
  std::cout << "r_s(z_star)  = " << rec.get_rs_star()/Mpc << " Mpc\n";
  std::cout << "r_d          = " << rec.get_rd()/Mpc << " Mpc\n";
  std::cout << "100 theta*   = " << 100.0*rec.get_theta_star() << "\n";

  // TODO: the sensitivity study: change omega_b, omega_c, Neff and Yp one at a
  // time and tabulate the percentage changes of the numbers above

  //-----------------------------------------------------------------------
  // Measuring H0 with the sound horizon. Flat LCDM, parameters h, omega_b, omega_c
  //-----------------------------------------------------------------------
  BAOData bao;
  bao.read(datadir + "desi_gaussian_bao_ALL_GCcomb_mean.txt", datadir + "desi_gaussian_bao_ALL_GCcomb_cov.txt");
  SupernovaData sn;
  sn.read(datadir + "PantheonPlusSH0ES.dat", datadir + "PantheonPlusSH0ES_STAT+SYS.cov");

  const double theta_obs = 1.04110e-2, theta_err = 0.00031e-2;   // Planck 2018: 100 theta* = 1.04110 +- 0.00031
  const double wb_bbn    = 0.02218,    wb_err    = 0.00055;      // BBN prior on omega_b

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

  Utils::StartTiming("one chi2 evaluation");
  chi2_H0({0.68, 0.0222, 0.12}, true, true);
  Utils::EndTiming("one chi2 evaluation");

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

  // Output perturbation quantities for a few k-values (choose your own)
  for(double k : {0.001, 0.01, 0.1})
    pert.output(k / Constants.Mpc, "perturbations_k" + std::to_string(k) + ".txt");

  // (Theta0 + Psi) at last scattering as a function of k, for the plot with the
  // analytical approximation (see "The acoustic oscillations" on the page)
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
  FSigma8Data fs8;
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
  std::cout << "sigma8 = " << power.get_sigma_R(0.0, 8.0/h) << "\n";

  //-----------------------------------------------------------------------
  // Compare with Planck TT (the 65 bins with 30 <= ell <= 2000), with and without lensing
  //-----------------------------------------------------------------------
  PlanckTTData planck;
  planck.read(datadir + "COM_PowerSpect_CMB-TT-binned_R3.01.txt", datadir + "lensing_ratio_planck2018.txt");

  // Unlensed model D_ell in muK^2
  auto Dl_model = [&](double ell){
    double T = TCMB * 1e6;
    return ell*(ell+1.0)/(2.0*M_PI) * T*T * power.get_cell_TT(ell);
  };
  planck.use_lensing = false;
  std::cout << "Planck TT chi2 (unlensed model): " << planck.chi2(planck.model_at_bins(Dl_model)) << " for " << planck.ell.size() << " bins\n";
  planck.use_lensing = true;
  std::cout << "Planck TT chi2 (lensed model):   " << planck.chi2(planck.model_at_bins(Dl_model)) << " for " << planck.ell.size() << " bins\n";

  //-----------------------------------------------------------------------
  // TODO: the Fisher forecast and the Gauss-Newton fit (see the page).
  // Parameters: h, omega_b, omega_c, lnA = ln(10^10 A_s e^{-2 tau}), n_s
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
  //-----------------------------------------------------------------------
}

//=========================================================================

int main(int argc, char **argv){
  Utils::StartTiming("Everything");

  int milestone = argc > 1 ? atoi(argv[1]) : 1;
  if(argc > 2) nsteps  = atoi(argv[2]);
  if(argc > 3) nchains = atoi(argv[3]);

  if(milestone == 1) milestone1();
  else if(milestone == 2) milestone2();
  else if(milestone == 3) milestone3();
  else if(milestone == 4) milestone4();
  else std::cout << "Usage: ./cmb <milestone 1-4> [nsteps] [nchains]\n";

  Utils::EndTiming("Everything");
}
