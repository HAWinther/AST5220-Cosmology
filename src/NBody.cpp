#include "NBody.h"
#include <omp.h>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <algorithm>
#include <numeric>
#include <chrono>

//====================================================
// Mesh (supplied)
//====================================================
Mesh::Mesh(int N) : N(N), Nz2(2*(N/2+1)){
  data = fftwf_alloc_real((size_t)N*N*Nz2);
  // FFTW_ESTIMATE makes the plans without touching the data (FFTW_MEASURE would be a
  // bit faster but overwrites the array while it tests algorithms)
  fwd = fftwf_plan_dft_r2c_3d(N, N, N, data, (fftwf_complex*)data, FFTW_ESTIMATE);
  bwd = fftwf_plan_dft_c2r_3d(N, N, N, (fftwf_complex*)data, data, FFTW_ESTIMATE);
}
Mesh::~Mesh(){ fftwf_destroy_plan(fwd); fftwf_destroy_plan(bwd); fftwf_free(data); }
void Mesh::zero(){ std::fill(data, data + (size_t)N*N*Nz2, 0.0f); }

//====================================================
// Growth factor (supplied). Solves D'' + (2 + dlnE/dlna) D' = 3/2 OmegaM(a) D in ln a
// with RK4, starting deep in matter domination where D = a.
//====================================================
Growth::Growth(double OmegaM) : OmegaM(OmegaM){
  int n = 20000; double l0 = log(1e-4), l1 = 0.0, h = (l1-l0)/n;
  double y = exp(l0), yp = exp(l0);
  auto rhs = [&](double l, double y, double yp, double &dy, double &dyp){
    double a = exp(l), E2 = OmegaM/(a*a*a) + 1 - OmegaM;
    double dlnE = -1.5*OmegaM/(a*a*a)/E2;
    dy = yp; dyp = -(2.0 + dlnE)*yp + 1.5*OmegaM/(a*a*a)/E2*y;
  };
  for(int i = 0; i <= n; i++){
    double l = l0 + i*h; lna.push_back(l); D.push_back(y); dD.push_back(yp);
    double k1,m1,k2,m2,k3,m3,k4,m4;
    rhs(l, y, yp, k1, m1); rhs(l+h/2, y+h/2*k1, yp+h/2*m1, k2, m2);
    rhs(l+h/2, y+h/2*k2, yp+h/2*m2, k3, m3); rhs(l+h, y+h*k3, yp+h*m3, k4, m4);
    y += h/6*(k1+2*k2+2*k3+k4); yp += h/6*(m1+2*m2+2*m3+m4);
  }
  double D0 = D.back(); for(auto &d : D) d /= D0; for(auto &d : dD) d /= D0;
}
static double lin_interp(const std::vector<double> &xs, const std::vector<double> &v, double x){
  double h = xs[1]-xs[0]; int i = std::min(std::max((int)((x-xs[0])/h), 0), (int)xs.size()-2);
  double t = (x - xs[i])/h; return v[i]*(1-t) + v[i+1]*t;
}
double Growth::operator()(double a) const { return lin_interp(lna, D, log(a)); }
double Growth::f(double a) const { return lin_interp(lna, dD, log(a))/lin_interp(lna, D, log(a)); }

//====================================================
// The simulation
//====================================================
NBodySimulation::NBodySimulation(double L, int Npart, int Nmesh, double OmegaM)
  : L(L), OmegaM(OmegaM), Npart(Npart), Nmesh(Nmesh){
  Np3 = (long)Npart*Npart*Npart;
  // Each particle carries an equal share of the total matter mass in the box:
  // m = rho_m L^3 / N^3 with rho_m = 2.775e11 OmegaM (Msun/h)/(Mpc/h)^3
  mpart = 2.77536627e11*OmegaM*L*L*L/Np3;
  x.resize(3*Np3); p.resize(3*Np3);
}

double NBodySimulation::E_of_a(double a) const { return sqrt(OmegaM/(a*a*a) + 1.0 - OmegaM); }

//====================================================
// Initial conditions
//====================================================
void NBodySimulation::initial_conditions(std::function<double(double)> Pk0, double a_ini, unsigned seed){
  int N = Npart; double N3 = (double)Np3, V = L*L*L, kf = 2*M_PI/L, cell = L/N;
  Growth D(OmegaM);
  Mesh g(N), disp(N);

  // White noise: a Gaussian random number in every cell. Its Fourier transform has
  // <|W(k)|^2> = N^3 for every k, and the right symmetry W(-k) = W(k)* automatically.
  // We draw the numbers in a fixed order from one generator, so a seed gives the same
  // initial conditions on every computer and for any number of threads.
  std::mt19937_64 rng(seed); std::normal_distribution<float> gauss(0.0f, 1.0f);
  for(int i = 0; i < N; i++) for(int j = 0; j < N; j++) for(int k = 0; k < N; k++) g.r(i,j,k) = gauss(rng);
  fftwf_execute(g.fwd);

  //=============================================================================
  // TODO: Make the initial conditions.
  //  1. Multiply each mode of the white noise g.c(i,j,k) by sqrt(N^3 P(k)/L^3), with
  //     k = kf*sqrt(ki^2 + kj^2 + k^2) and ki = kindex(i,N). This gives
  //     <|delta_k|^2> = N^6 P(k)/L^3. Set the k = 0 mode (the mean) to zero.
  //  2. For each dim = 0,1,2: fill disp.c(i,j,k) with the displacement
  //     Psi_dim(k) = i k_dim delta(k)/k^2 (remember i*(re + i im) = -im + i re), set
  //     the Nyquist planes k_dim = +-N/2 to zero (no partner -k on the grid), transform
  //     back with fftwf_execute(disp.bwd) and divide by N^3.
  //  3. Zel'dovich: the particle on the lattice point q (index (i*N + j)*N + k) gets
  //       x = q + D(a_ini) Psi(q)                 (wrap into [0, L) with fmod)
  //       p = a_ini^2 E(a_ini) f(a_ini) D(a_ini) Psi(q)
  //     Use D(a_ini) and D.f(a_ini) from the Growth object above.
  // Test: measure P(k) of the ICs (the run does this, pk_z49.00.txt): the column P_raw
  // should equal D(a_ini)^2 P(k) up to sample variance (do not subtract shot noise for
  // particles on a lattice). The rms displacement D(1) Psi is about 5.6 Mpc/h for Planck.
  //=============================================================================
}

//====================================================
// Cloud-in-cell
//====================================================
void NBodySimulation::cic_density(Mesh &m) const{
  int N = m.N; double cell = L/N, w = (double)N*N*N/Np3;   // w: so that a uniform distribution gives density 1
  m.zero();
  //=============================================================================
  // TODO: Cloud-in-cell assignment. For each particle, find the cell i0 = floor(x/cell)
  // in each dimension and the fractional offset d = x/cell - i0. Add the weight
  //   w * prod_dim (d or 1-d)
  // to the 8 cells i0 + (0 or 1) in each dimension, with periodic wrapping.
  // If you parallelise the loop with OpenMP, use #pragma omp atomic for the additions.
  // Test: the sum of m.r over all cells (before subtracting 1) must be N^3.
  //=============================================================================
  // density -> density contrast delta = rho/rho_mean - 1
  #pragma omp parallel for
  for(int i = 0; i < N; i++) for(int j = 0; j < N; j++) for(int k = 0; k < N; k++) m.r(i,j,k) -= 1.0f;
}

double NBodySimulation::cic_interpolate(Mesh &m, const float *xp) const{
  double s = 0;
  //=============================================================================
  // TODO: Cloud-in-cell interpolation: the same 8 cells and weights as in cic_density
  // (without w), summing weight * m.r(I,J,K). Using the same kernel for assignment and
  // interpolation makes the force between two particles symmetric (no self-force).
  //=============================================================================
  (void) m; (void) xp;
  return s;
}

//====================================================
// Gravity and the kick
//====================================================
void NBodySimulation::kick(double K, Mesh &dens, Mesh &work, std::string pkfile, double a){
  int N = dens.N; double kf = 2*M_PI/L;
  cic_density(dens);
  fftwf_execute(dens.fwd);              // dens now holds delta(k)
  if(pkfile != "") power_spectrum(dens, pkfile, a);
  if(K == 0) return;
  for(int dim = 0; dim < 3; dim++){     // one force component at a time to save memory
    //=============================================================================
    // TODO: fill work.c(i,j,k) with the force component F_dim(k) = -i k_dim psi(k),
    // where psi(k) = -(3/2) OmegaM delta(k)/k^2 is the solution of the Poisson equation
    // nabla^2 psi = (3/2) OmegaM delta. Set k = 0 and the Nyquist planes k_dim = +-N/2
    // to zero. The rest (transform back, interpolate to particles, kick) is done below.
    // Test: put a single particle in the box and check that the force falls as 1/r^2
    // for r larger than about 2 cells.
    //=============================================================================
    fftwf_execute(work.bwd);
    double nrm = 1.0/((double)N*N*N);   // FFTW's backward transform is not normalised
    #pragma omp parallel for schedule(static)
    for(long q = 0; q < Np3; q++) p[3*q+dim] += K*nrm*cic_interpolate(work, &x[3*q]);
  }
}

void NBodySimulation::drift(double Dr){
  #pragma omp parallel for
  for(long q = 0; q < 3*Np3; q++){
    float v = x[q] + Dr*p[q];
    v = fmodf(v, (float)L); if(v < 0) v += L; if(v >= L) v -= L;   // periodic box
    x[q] = v;
  }
}

//====================================================
// Power spectrum estimator
//====================================================
void NBodySimulation::power_spectrum(Mesh &m, std::string filename, double a) const{
  int N = m.N; double kf = 2*M_PI/L, kny = M_PI*N/L;
  // 60 logarithmic bins from the fundamental mode k_f = 2pi/L to the Nyquist frequency pi N/L
  int nb = 60; double lkmin = log(kf), lkmax = log(kny);
  std::vector<double> Pk(nb, 0), kk(nb, 0), cnt(nb, 0);
  double norm = L*L*L/pow((double)N, 6);   // P = L^3/N^6 |delta_k|^2 for FFTW's unnormalised transform
  double shot = L*L*L/Np3;                 // Poisson shot noise 1/nbar of the particles
  //=============================================================================
  // TODO: Loop over all stored modes (k_z = 0..N/2), compute |k| and the bin
  //   b = (int)((log(k) - lkmin)/(lkmax - lkmin)*nb)
  // and add to Pk[b] the power |delta_k|^2 * norm / W(k)^2 - shot, where
  //   W(k) = prod_i [sin(pi k_i/N)/(pi k_i/N)]^2    (the CIC window, k_i = integer wavenumbers)
  // Count the modes with 0 < k_z < N/2 twice (their mirrors -k are not stored),
  // and add |k| to kk[b] and the count to cnt[b] (the output is the mean in each bin).
  // Skip k = 0 and |k| >= k_Ny.
  //=============================================================================
  std::ofstream fp(filename);
  fp << "# a = " << a << "  z = " << 1/a-1 << "  shot noise L^3/N = " << shot << "\n";
  fp << "# k [h/Mpc]  P(k) [(Mpc/h)^3, shot noise subtracted]  P_raw  Nmodes\n";
  for(int b = 0; b < nb; b++) if(cnt[b] > 0) fp << kk[b]/cnt[b] << " " << Pk[b]/cnt[b] << " " << Pk[b]/cnt[b] + shot << " " << cnt[b] << "\n";
}

//====================================================
// Friends-of-friends
//====================================================
// Union-find (disjoint sets) with path halving: find() returns the root of a group,
// unite() merges two groups. Linking all pairs closer than the linking length and
// then reading off the roots gives the FoF groups. (Supplied.)
struct UnionFind{
  std::vector<int> par;
  UnionFind(long n) : par(n){ std::iota(par.begin(), par.end(), 0); }
  int find(int i){ while(par[i] != i){ par[i] = par[par[i]]; i = par[i]; } return i; }
  void unite(int a, int b){ a = find(a); b = find(b); if(a != b){ if(a < b) par[b] = a; else par[a] = b; } }
};

void NBodySimulation::friends_of_friends(double b, int nmin, std::string filename) const{
  double ll = b*L/Npart;                      // linking length in Mpc/h
  // Sort the particles into cells of size >= ll: then every pair closer than ll is in the
  // same cell or in neighbouring cells, so we only need to check 27 cells per particle.
  int Nc = std::max(3, (int)floor(L/ll)); double cell = L/Nc;
  auto cid = [&](int i, int j, int k){ return ((uint64_t)i*Nc + j)*Nc + k; };
  std::vector<uint64_t> key(Np3); std::vector<int> idx(Np3);
  #pragma omp parallel for
  for(long p = 0; p < Np3; p++){
    int c[3]; for(int d = 0; d < 3; d++){ c[d] = (int)(x[3*p+d]/cell); if(c[d] >= Nc) c[d] -= Nc; if(c[d] < 0) c[d] += Nc; }
    key[p] = cid(c[0], c[1], c[2]);
  }
  std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(), [&](int a, int b){ return key[a] < key[b]; });
  std::vector<uint64_t> skey(Np3); for(long q = 0; q < Np3; q++) skey[q] = key[idx[q]];
  // The particles in cell kk are idx[s..e) with [s, e) found by binary search in the sorted keys
  auto range = [&](uint64_t kk, long &s, long &e){
    s = std::lower_bound(skey.begin(), skey.end(), kk) - skey.begin();
    e = std::upper_bound(skey.begin()+s, skey.end(), kk) - skey.begin(); };

  UnionFind uf(Np3);
  //=============================================================================
  // TODO: Link all pairs closer than the linking length ll with uf.unite(pa, pb).
  // Loop over the occupied cells (runs of equal skey), and for each cell over its own
  // particles and those of its 26 neighbours (use range() for a neighbour cell). To
  // visit each pair of cells only once, use the cell itself and the 13 neighbours with
  //   code = (di+1)*9 + (dj+1)*3 + (dk+1) > 13.
  // Distances must use the periodic box: dx -> dx - L if dx > L/2, dx + L if dx < -L/2.
  // Test: with 256^3 particles in 500 Mpc/h you should find about 40 000 halos with
  // >= 20 particles at z = 0; it should take well under a minute.
  //=============================================================================

  // Collect the groups with at least nmin particles (supplied)
  std::vector<int> root(Np3), size(Np3, 0), hid(Np3, -1);
  for(long p = 0; p < Np3; p++){ root[p] = uf.find(p); size[root[p]]++; }
  int nh = 0;
  for(long p = 0; p < Np3; p++) if(root[p] == p && size[p] >= nmin) hid[p] = nh++;
  std::vector<double> com(3*nh, 0.0); std::vector<int> ref(nh, -1), np(nh, 0);
  for(long p = 0; p < Np3; p++){
    int h = hid[root[p]]; if(h < 0) continue;
    if(ref[h] < 0) ref[h] = p;   // centre of mass relative to one member (periodic box)
    for(int d = 0; d < 3; d++){ double dx = x[3*p+d] - x[3*ref[h]+d]; if(dx > L/2) dx -= L; if(dx < -L/2) dx += L; com[3*h+d] += dx; }
    np[h]++;
  }
  std::ofstream fp(filename);
  fp << "# FoF halos, linking length " << ll << " Mpc/h (b = " << b << "), m_part = " << mpart << " Msun/h, Nmin = " << nmin << "\n";
  fp << "# Npart  M [Msun/h]  x y z [Mpc/h]\n";
  for(int h = 0; h < nh; h++){
    fp << np[h] << " " << np[h]*mpart;
    for(int d = 0; d < 3; d++){ double c = x[3*ref[h]+d] + com[3*h+d]/np[h]; c = fmod(c + L, L); fp << " " << c; }
    fp << "\n";
  }
  std::cout << "  FoF: " << nh << " halos with >= " << nmin << " particles\n" << std::flush;
}

void NBodySimulation::write_slice(double thickness, std::string filename) const{
  int N = 512; std::vector<float> img(N*N, 0);
  for(long p = 0; p < Np3; p++) if(x[3*p+2] < thickness){ int i = x[3*p]/L*N, j = x[3*p+1]/L*N; img[(i%N)*N + j%N] += 1; }
  FILE *fp = fopen(filename.c_str(), "wb"); fwrite(img.data(), sizeof(float), N*N, fp); fclose(fp);
}

//====================================================
// Time stepping (supplied): kick-drift-kick leapfrog in a, with steps uniform in ln a.
// The kick and drift factors are the exact integrals of the prefactors over each step.
//====================================================
static double simpson(std::function<double(double)> f, double a, double b, int n = 200){
  double h = (b-a)/n, s = f(a) + f(b);
  for(int i = 1; i < n; i++) s += f(a+i*h)*(i%2 ? 4 : 2);
  return s*h/3.0;
}

void NBodySimulation::run(double a_ini, int nsteps, std::vector<double> zout, std::string outdir){
  auto t0 = std::chrono::steady_clock::now();
  auto elapsed = [&](){ return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
  // Step boundaries: uniform in ln a, adjusted so that every output redshift is hit exactly
  std::vector<double> agrid = {a_ini};
  std::sort(zout.begin(), zout.end(), std::greater<double>());
  { int used = 0; double lai = log(a_ini);
    for(size_t o = 0; o < zout.size(); o++){
      double l0 = log(agrid.back()), l1 = log(1/(1+zout[o]));
      int n = (o+1 == zout.size()) ? nsteps - used : std::max(1, (int)std::round(nsteps*(l1-l0)/(0-lai)));
      for(int s = 1; s <= n; s++) agrid.push_back(exp(l0 + (l1-l0)*s/n));
      used += n;
    } }
  auto Kint = [&](double a1, double a2){ return simpson([&](double a){ return 1.0/(a*a*E_of_a(a)); }, a1, a2); };
  auto Dint = [&](double a1, double a2){ return simpson([&](double a){ return 1.0/(a*a*a*E_of_a(a)); }, a1, a2); };
  auto is_out = [&](double a){ for(double z : zout) if(fabs(a - 1/(1+z)) < 1e-10) return true; return false; };

  Mesh dens(Nmesh), work(Nmesh);
  char buf[512];
  sprintf(buf, "%s/pk_z%.2f.txt", outdir.c_str(), 1/a_ini-1);
  kick(0.0, dens, work, buf, a_ini);                                   // P(k) of the initial conditions
  sprintf(buf, "%s/slice_z%.2f.bin", outdir.c_str(), 1/a_ini-1); write_slice(20.0, buf);
  kick(Kint(agrid[0], sqrt(agrid[0]*agrid[1])), dens, work);           // first half kick
  for(size_t s = 1; s < agrid.size(); s++){
    double a0 = agrid[s-1], a1 = agrid[s], ah0 = sqrt(a0*a1);
    double ah1 = (s+1 < agrid.size()) ? sqrt(a1*agrid[s+1]) : a1;
    drift(Dint(a0, a1));
    if(!is_out(a1)){ kick(Kint(ah0, ah1), dens, work); continue; }
    // Output: kick to a1 so that positions and momenta are at the same time, write, then kick on
    double z = 1/a1 - 1;
    sprintf(buf, "%s/pk_z%.2f.txt", outdir.c_str(), z);
    kick(Kint(ah0, a1), dens, work, buf, a1);
    std::cout << "Step " << s << " z = " << z << " (" << elapsed() << " s)\n" << std::flush;
    sprintf(buf, "%s/halos_z%.2f.txt", outdir.c_str(), z); friends_of_friends(0.2, 20, buf);
    sprintf(buf, "%s/slice_z%.2f.bin", outdir.c_str(), z); write_slice(20.0, buf);
    if(ah1 > a1) kick(Kint(a1, ah1), dens, work);
  }
  std::cout << "Done (" << elapsed() << " s)\n";
}
