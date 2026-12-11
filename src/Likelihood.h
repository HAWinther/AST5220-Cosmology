#ifndef _LIKELIHOOD_HEADER
#define _LIKELIHOOD_HEADER
//====================================================================================
// Likelihoods and a Metropolis MCMC sampler for AST5220. You do not need to change
// this file, but read it: everything here is explained on the milestone pages
// ("Fitting a model to data" on the Milestone I page).
//
//  - SupernovaData   : Pantheon+ (full STAT+SYS covariance, absolute magnitude M
//                      marginalised analytically: chi2 = A - B^2/F)
//  - BAOData         : DESI DR2 BAO (full covariance). Uncalibrated: pass r_d = (h r_d)/h
//                      with h r_d a free parameter (Milestone I); calibrated: pass r_d
//                      from your recombination code (Milestone II)
//  - ChronometerData : cosmic chronometers H(z) (uncorrelated errors)
//  - FSigma8Data     : f sigma8(z) from SDSS DR16 redshift-space distortions (Milestone III)
//  - PlanckTTData    : binned Planck 2018 TT with the lensing-ratio correction (Milestone IV)
//  - run_mcmc        : generic Metropolis sampler. Writes EVERY step (a rejected proposal
//                      repeats the current point) and adapts the proposal covariance
//                      during the first half of the chain (burn-in)
//
// The likelihoods need these functions from your BackgroundCosmology:
//   H_of_x(x) and get_transverse_comoving_distance_of_x(x)   (SI units)
//====================================================================================
#include "Utils.h"
#include "BackgroundCosmology.h"
#include <fstream>
#include <sstream>
#include <random>
#include <functional>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_matrix.h>

// Invert a symmetric positive definite matrix (a covariance matrix) stored as a flat
// row-major vector: element (i,j) is C[i*n+j]. Uses a Cholesky decomposition (GSL),
// which only works if C is positive definite, i.e. a valid covariance matrix.
inline Vector invert_spd(const Vector &C, int n){
  gsl_matrix *m = gsl_matrix_alloc(n,n);
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) gsl_matrix_set(m,i,j,C[i*n+j]);
  if(gsl_linalg_cholesky_decomp1(m)) throw std::runtime_error("cov not SPD");
  gsl_linalg_cholesky_invert(m);
  Vector Ci(n*n);
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) Ci[i*n+j]=gsl_matrix_get(m,i,j);
  gsl_matrix_free(m);
  return Ci;
}

//------------------------------------------------------------------------------------
// Pantheon+ supernovae. For each SN we read the redshift zHD (corrected for our motion
// and peculiar velocities; used for the distance), the heliocentric redshift zHEL (used
// in the (1+z) factor of the luminosity distance) and the apparent magnitude mb.
// The model is mb = M + 5 log10(dL/Mpc) + 25 where M is the (unknown) absolute magnitude.
struct SupernovaData {
  Vector zHD, zHEL, mb;
  Vector Cinv; int n = 0;
  double C_sum = 0.0;  // 1^T C^-1 1
  Vector Cinv_1;       // C^-1 1
  // zmin = 0.01: SNe closer than this are left out because their redshifts are dominated
  // by peculiar velocities (a few hundred km/s compared to cz < 3000 km/s)
  void read(std::string datafile, std::string covfile, double zmin = 0.01){
    std::ifstream fp(datafile); if(!fp) throw std::runtime_error("cannot open "+datafile);
    std::string line; std::getline(fp,line);   // the first line is a header
    std::vector<int> keep; int row = 0;          // rows of the full file that we keep
    while(std::getline(fp,line)){
      std::istringstream ss(line); std::string cid; int ids; double zhd,zhderr,zcmb,zcmberr,zhel,zhelerr,m;
      ss >> cid >> ids >> zhd >> zhderr >> zcmb >> zcmberr >> zhel >> zhelerr >> m;
      if(zhd > zmin){ keep.push_back(row); zHD.push_back(zhd); zHEL.push_back(zhel); mb.push_back(m); }
      row++;
    }
    // The covariance file starts with N (number of SNe) followed by the N x N matrix.
    // We keep the rows/columns of the SNe that passed the zmin cut.
    std::ifstream fc(covfile); int N; fc >> N; if(N!=row) throw std::runtime_error("cov size mismatch");
    Vector C(N*(size_t)N); for(auto &c : C) fc >> c;
    n = keep.size();
    Vector Cs(n*n);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) Cs[i*n+j] = C[keep[i]*(size_t)N+keep[j]];
    Cinv = invert_spd(Cs, n);
    Cinv_1.assign(n,0.0);
    for(int i=0;i<n;i++){ for(int j=0;j<n;j++) Cinv_1[i]+=Cinv[i*n+j]; C_sum += Cinv_1[i]; }
    std::cout << "Pantheon+: using " << n << " of " << N << " SNe (zHD > " << zmin << ")\n";
  }
  // chi2 marginalised over M (and hence also over H0):  chi2 = A - B^2/C
  // with d = mb - 5 log10(dL/Mpc) - 25 (the residual without M), A = d^T C^-1 d,
  // B = 1^T C^-1 d and C = 1^T C^-1 1. This is chi2 minimised over a constant offset
  // M, which is the same as integrating over M with a flat prior (up to a constant).
  // Since dL is proportional to 1/H0, H0 only shifts the offset as well, so SNe
  // alone do not constrain h.
  double chi2(const BackgroundCosmology &cosmo) const {
    Vector d(n);
    for(int i=0;i<n;i++){
      double x = -log(1.0+zHD[i]);
      double DM = cosmo.get_transverse_comoving_distance_of_x(x) / Constants.Mpc;
      double dL = (1.0+zHEL[i]) * DM;   // note: (1+z_hel), D_M evaluated at z_HD
      d[i] = mb[i] - (5.0*log10(dL) + 25.0);   // distance modulus with dL in Mpc: 5 log10(dL/10pc) = 5 log10(dL/Mpc) + 25
    }
    double A=0, B=0;
    for(int i=0;i<n;i++){
      double tmp=0; const double *row=&Cinv[i*n];
      for(int j=0;j<n;j++) tmp += row[j]*d[j];
      A += d[i]*tmp; B += Cinv_1[i]*d[i];
    }
    return A - B*B/C_sum;
  }
};

//------------------------------------------------------------------------------------
// DESI DR2 BAO. Each line of the mean file is: z  value  type, where type says which
// distance is measured in units of the sound horizon r_d:
//   DM_over_rs : transverse comoving distance D_M(z)/r_d
//   DH_over_rs : Hubble distance D_H(z)/r_d = c/(H(z) r_d)
//   DV_over_rs : angle-averaged distance D_V/r_d = (z D_M^2 D_H)^(1/3)/r_d
// The covariance file holds the full n x n covariance matrix.
struct BAOData {
  Vector z; std::vector<std::string> type; Vector val; Vector Cinv; int n=0;
  void read(std::string meanfile, std::string covfile){
    std::ifstream fp(meanfile); std::string line;
    while(std::getline(fp,line)){
      if(line.empty() || line[0]=='#') continue;
      std::istringstream ss(line); double zz, v; std::string t; ss >> zz >> v >> t;
      z.push_back(zz); val.push_back(v); type.push_back(t);
    }
    n = z.size();
    std::ifstream fc(covfile); Vector C(n*n); for(auto &c : C) fc >> c;
    Cinv = invert_spd(C,n);
    std::cout << "DESI BAO: " << n << " measurements\n";
  }
  // rd in Mpc. For uncalibrated BAO pass rd = (h r_d)/h.
  double chi2(const BackgroundCosmology &cosmo, double rd_Mpc) const {
    Vector d(n);
    for(int i=0;i<n;i++){
      double x = -log(1.0+z[i]);
      double DM = cosmo.get_transverse_comoving_distance_of_x(x)/Constants.Mpc;
      double DH = Constants.c/cosmo.H_of_x(x)/Constants.Mpc;   // Hubble distance c/H(z) in Mpc
      double th;
      if(type[i]=="DM_over_rs") th = DM/rd_Mpc;
      else if(type[i]=="DH_over_rs") th = DH/rd_Mpc;
      else if(type[i]=="DV_over_rs") th = pow(z[i]*DM*DM*DH, 1.0/3.0)/rd_Mpc;
      else throw std::runtime_error("unknown BAO type "+type[i]);
      d[i] = th - val[i];
    }
    double c2=0; for(int i=0;i<n;i++) for(int j=0;j<n;j++) c2 += d[i]*Cinv[i*n+j]*d[j];
    return c2;
  }
};

//------------------------------------------------------------------------------------
// Cosmic chronometers: H(z) measured from the age difference of passively evolving
// galaxies. File: z, H in km/s/Mpc, error in km/s/Mpc (comma or space separated).
// The errors are treated as uncorrelated.
struct ChronometerData {
  Vector z, H, err;
  void read(std::string file){
    std::ifstream fp(file); std::string line;
    while(std::getline(fp,line)){
      if(line.empty() || line[0]=='#') continue;
      for(auto &ch : line) if(ch==',') ch=' ';
      std::istringstream ss(line); double a,b,c; ss>>a>>b>>c;
      z.push_back(a); H.push_back(b); err.push_back(c);
    }
    std::cout << "Chronometers: " << z.size() << " points\n";
  }
  double chi2(const BackgroundCosmology &cosmo) const {
    double c2=0;
    for(size_t i=0;i<z.size();i++){
      // H_of_x is in SI units (1/s); dividing by (1 km/s)/Mpc = 1e3/Mpc gives km/s/Mpc
      double Hth = cosmo.H_of_x(-log(1+z[i])) / (1e3/Constants.Mpc);
      c2 += pow((Hth-H[i])/err[i],2);
    }
    return c2;
  }
};

//------------------------------------------------------------------------------------
// f sigma8(z) from redshift-space distortions (Milestone III). File: z  fsigma8  error
// You supply the model prediction at the data redshifts.
//------------------------------------------------------------------------------------
struct FSigma8Data {
  Vector z, fs8, err;
  void read(std::string file){
    std::ifstream fp(file); if(!fp) throw std::runtime_error("cannot open "+file);
    std::string line;
    while(std::getline(fp,line)){
      if(line.empty() || line[0]=='#') continue;
      std::istringstream ss(line); double a,b,c; ss>>a>>b>>c;
      z.push_back(a); fs8.push_back(b); err.push_back(c);
    }
    std::cout << "f sigma8: " << z.size() << " points\n";
  }
  // model[i] = f sigma8 predicted at z[i]
  double chi2(const Vector &model) const {
    double c2=0;
    for(size_t i=0;i<z.size();i++) c2 += pow((model[i]-fs8[i])/err[i],2);
    return c2;
  }
};

//------------------------------------------------------------------------------------
// Binned Planck 2018 TT (Milestone IV), bins with lmin <= ell <= lmax (default: the 65
// bins 30 <= ell <= 2000 whose centres are below 1990, so the bin edges stay within
// the ell range we compute), errors treated
// as uncorrelated. D_ell = ell(ell+1)C_ell/2pi in muK^2. The lensing ratio
// (lensed/unlensed TT from CAMB) multiplies the MODEL, never the data.
//------------------------------------------------------------------------------------
struct PlanckTTData {
  Vector ell, D, err;
  Spline lensing_ratio{"lensing_ratio_TT"};
  bool use_lensing = true;
  void read(std::string datafile, std::string lensfile, double lmin = 30, double lmax = 1990){
    std::ifstream fp(datafile); if(!fp) throw std::runtime_error("cannot open "+datafile);
    std::string line;
    while(std::getline(fp,line)){
      if(line.empty() || line[0]=='#') continue;
      std::istringstream ss(line); double l,d,em,ep; ss>>l>>d>>em>>ep;
      if(l < lmin || l > lmax) continue;
      // The file gives asymmetric errors (minus, plus); we use their average
      ell.push_back(l); D.push_back(d); err.push_back(0.5*(em+ep));
    }
    Vector l, r;
    std::ifstream fl(lensfile); if(!fl) throw std::runtime_error("cannot open "+lensfile);
    while(std::getline(fl,line)){
      if(line.empty() || line[0]=='#') continue;
      std::istringstream ss(line); double a,b; ss>>a>>b; l.push_back(a); r.push_back(b);
    }
    lensing_ratio.create(l, r);
    std::cout << "Planck TT: " << ell.size() << " bins with " << lmin << " <= ell <= " << lmax << "\n";
  }
  // Model D_ell (unlensed, muK^2) at the bin centres, with the lensing correction applied
  // Dl_unlensed(ell) is any function, e.g. a lambda that evaluates your spline
  Vector model_at_bins(std::function<double(double)> Dl_unlensed) const {
    Vector m(ell.size());
    for(size_t i=0;i<ell.size();i++)
      m[i] = Dl_unlensed(ell[i]) * (use_lensing ? lensing_ratio(ell[i]) : 1.0);
    return m;
  }
  double chi2(const Vector &model) const {
    double c2=0;
    for(size_t i=0;i<ell.size();i++) c2 += pow((D[i]-model[i])/err[i],2);
    return c2;
  }
};

//------------------------------------------------------------------------------------
// Generic Metropolis MCMC. Writes every step (repeated points included!) as
//   chi2  p_0 ... p_{n-1}
// Proposal covariance adapted from the chain during the first half (burn-in), then frozen.
// Returns the best-fit point.
//------------------------------------------------------------------------------------
using Chi2Function = std::function<double(const Vector&)>;
//
//   chi2f   : function returning chi2 for a parameter vector (return a huge number or
//             NaN for unphysical parameters; those points are always rejected)
//   p0      : starting point;   sigma0: initial step sizes (~ expected errors)
//   pmin/pmax: flat prior ranges
//   names   : parameter names, written as a header line "# chi2 name0 name1 ..."
//------------------------------------------------------------------------------------
inline Vector run_mcmc(Chi2Function chi2f, Vector p0, Vector sigma0, Vector pmin, Vector pmax,
    int nsteps, std::string outfile, unsigned seed = 1234, std::vector<std::string> names = {}){
  const int d = p0.size();
  std::mt19937 gen(seed); std::normal_distribution<double> nd(0,1); std::uniform_real_distribution<double> ud(0,1);
  // Proposal: a step is q = p + L g with g a vector of standard normal numbers, so
  // the steps have covariance Sigma = L L^T. We start with a diagonal Sigma with
  // the step sizes sigma0 on the diagonal.
  Vector L(d*d,0.0); for(int i=0;i<d;i++) L[i*d+i]=sigma0[i];
  auto in_prior = [&](const Vector &p){ for(int i=0;i<d;i++) if(p[i]<pmin[i]||p[i]>pmax[i]) return false; return true; };
  Vector p = p0; double c = chi2f(p);
  if(!std::isfinite(c)) throw std::runtime_error("run_mcmc: chi2 at the starting point is not finite");
  Vector best = p; double cbest = c;
  std::ofstream fp(outfile);
  fp << "# chi2"; for(int i=0;i<d;i++) fp << " " << (i<(int)names.size() ? names[i] : "p"+std::to_string(i)); fp << "\n";
  std::vector<Vector> hist; int nacc=0;
  for(int step=0; step<nsteps; step++){
    Vector g(d), q(d);
    for(int i=0;i<d;i++) g[i]=nd(gen);
    for(int i=0;i<d;i++){ q[i]=p[i]; for(int j=0;j<=i;j++) q[i]+=L[i*d+j]*g[j]; }
    if(in_prior(q)){
      double cq = chi2f(q);
      // Metropolis rule: always accept a better point; accept a worse one with probability
      // L(q)/L(p) = exp(-(chi2_q - chi2_p)/2). Points outside the prior are always rejected.
      if(std::isfinite(cq) && (cq < c || ud(gen) < exp(-0.5*(cq-c)))){ p=q; c=cq; nacc++; }
    }
    if(c < cbest){ cbest=c; best=p; }
    fp << c; for(int i=0;i<d;i++) fp << " " << p[i]; fp << "\n";
    hist.push_back(p);
    // Adapt the proposal every 1000 steps during the first half of the chain (burn-in):
    // estimate the covariance of the parameters from the later half of the steps so far
    // and use it (scaled, see below) as the new proposal covariance. After the first half
    // the proposal is frozen, so the second half is a proper Markov chain: use only the
    // second half of the chain for your results.
    if(step < nsteps/2 && (step+1)%1000==0){
      int start = hist.size()/2;  // use the later half of history
      Vector mean(d,0.0), S(d*d,0.0); int m = hist.size()-start;
      for(int k=start;k<(int)hist.size();k++) for(int i=0;i<d;i++) mean[i]+=hist[k][i]/m;
      for(int k=start;k<(int)hist.size();k++) for(int i=0;i<d;i++) for(int j=0;j<d;j++)
        S[i*d+j] += (hist[k][i]-mean[i])*(hist[k][j]-mean[j])/(m-1);
      // 2.38^2/d is the optimal scaling of a Gaussian proposal for a Gaussian posterior in
      // d dimensions (Gelman, Roberts & Gilks 1996); it gives an acceptance rate of about 0.23-0.44
      double f = 2.38*2.38/d;
      for(auto &s : S) s *= f;
      // Cholesky decomposition S = L L^T. The 1e-12 on the diagonal guards against a
      // singular S (e.g. a parameter that has not moved yet); if it still fails we keep the old proposal
      gsl_matrix *M = gsl_matrix_alloc(d,d);
      for(int i=0;i<d;i++) for(int j=0;j<d;j++) gsl_matrix_set(M,i,j,S[i*d+j]+ (i==j ? 1e-12 : 0));
      gsl_set_error_handler_off();
      if(gsl_linalg_cholesky_decomp1(M)==0)
        for(int i=0;i<d;i++) for(int j=0;j<d;j++) L[i*d+j] = (j<=i) ? gsl_matrix_get(M,i,j) : 0.0;
      gsl_matrix_free(M);
    }
    // Print progress ten times per chain
    if((step+1) % (nsteps/10 > 0 ? nsteps/10 : 1) == 0)
      std::cout << "  " << outfile << ": step " << step+1 << " / " << nsteps << " acceptance so far " << double(nacc)/(step+1) << "\n" << std::flush;
  }
  std::cout << "MCMC " << outfile << ": acceptance " << double(nacc)/nsteps << " best chi2 " << cbest << "\n";
  return best;
}

#endif
