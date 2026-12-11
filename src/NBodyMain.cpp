//====================================================================================
// Milestone V: run the particle-mesh N-body simulation.
//
// Usage: ./nbody <pk_lin_file> <outdir> [L Npart Nmesh nsteps seed]
//   pk_lin_file : linear P(k) at z = 0 from ./cmb 5 (columns k [h/Mpc], P [(Mpc/h)^3];
//                 OmegaM is read from the header line)
//   L      : box size in Mpc/h               (default 500)
//   Npart  : particles per dimension         (default 256, i.e. 16.7 million particles)
//   Nmesh  : gravity mesh cells per dimension (default 512 = 2 x Npart)
//   nsteps : number of time steps            (default 100)
//   seed   : random seed of the initial conditions (default 1)
//
// Start small while developing, e.g.  ./nbody pk_lin_z0.txt out 250 64 128 50 1
// (a few seconds). The default run needs about 2 GB of memory and 5-15 minutes.
//====================================================================================
#include "NBody.h"
#include <omp.h>
#include <fstream>
#include <sstream>
#include <iostream>
#include <cmath>
#include <algorithm>

int main(int argc, char **argv){
  if(argc < 3){ std::cerr << "Usage: ./nbody pk_lin_file outdir [L Npart Nmesh nsteps seed]\n"; return 1; }
  std::string pkfile = argv[1], outdir = argv[2];
  double L    = argc > 3 ? atof(argv[3]) : 500.0;
  int Npart   = argc > 4 ? atoi(argv[4]) : 256;
  int Nmesh   = argc > 5 ? atoi(argv[5]) : 2*Npart;
  int nsteps  = argc > 6 ? atoi(argv[6]) : 100;
  unsigned seed = argc > 7 ? atoi(argv[7]) : 1;

  // Start at z = 49: early enough that the Zel'dovich approximation is accurate on all
  // scales in the box, late enough that the initial displacements are much larger than
  // float round-off. Outputs at these redshifts:
  const double z_ini = 49.0;
  const std::vector<double> zout = {3.0, 2.0, 1.0, 0.5, 0.0};

  // Read the linear P(k) table and OmegaM from its header
  std::vector<double> lnk, lnP; double OmegaM = -1;
  { std::ifstream fp(pkfile); if(!fp){ std::cerr << "cannot open " << pkfile << "\n"; return 1; }
    std::string line;
    while(std::getline(fp, line)){
      if(line[0] == '#'){ auto p = line.find("OmegaM = "); if(p != std::string::npos) OmegaM = atof(line.c_str()+p+9); continue; }
      double k, P; if(sscanf(line.c_str(), "%lf %lf", &k, &P) == 2){ lnk.push_back(log(k)); lnP.push_back(log(P)); }
    } }
  if(OmegaM < 0){ std::cerr << "no 'OmegaM = ' in the header of " << pkfile << "\n"; return 1; }
  // Log-log interpolation, with power laws outside the table
  auto Pk0 = [&](double k){
    double l = log(k); int n = lnk.size();
    if(l <= lnk[0]) return exp(lnP[0] + (l - lnk[0]));
    if(l >= lnk[n-1]) return exp(lnP[n-1] + (lnP[n-1]-lnP[n-2])/(lnk[n-1]-lnk[n-2])*(l - lnk[n-1]));
    int i = std::upper_bound(lnk.begin(), lnk.end(), l) - lnk.begin() - 1;
    double t = (l - lnk[i])/(lnk[i+1]-lnk[i]); return exp(lnP[i]*(1-t) + lnP[i+1]*t);
  };

  fftwf_init_threads();
  fftwf_plan_with_nthreads(omp_get_max_threads());

  NBodySimulation sim(L, Npart, Nmesh, OmegaM);
  std::cout << "L = " << L << " Mpc/h, " << Npart << "^3 particles, " << Nmesh << "^3 mesh, OmegaM = " << OmegaM
            << ", particle mass " << sim.mpart << " Msun/h\n";
  sim.initial_conditions(Pk0, 1.0/(1+z_ini), seed);
  sim.run(1.0/(1+z_ini), nsteps, zout, outdir);
}
