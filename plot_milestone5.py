"""
Milestone V: plots of the outputs of ./cmb 5 and ./nbody.

Usage (from the folder you ran the codes in):
  python3 plot_milestone5.py --sims output_seed1 output_seed2 ... --L 500 --data data/

Makes:
  milestone5_slices.png        density slices at z = 49, 2, 0 from the first simulation
  milestone5_pofk.png          P(k) from the simulations vs linear theory and halofit
  milestone5_massfunction.png  FoF mass function vs Press-Schechter and Sheth-Tormen
  milestone5_clusterfit.png    CCCP counts with the best fit, and the (OmegaM, sigma8) contours
Any plot whose input files are missing is skipped.
"""
import argparse, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--sims", nargs="*", default=[], help="output folders of ./nbody (several seeds are averaged)")
ap.add_argument("--L", type=float, default=500.0, help="box size of the simulations in Mpc/h")
ap.add_argument("--npart", type=int, default=256, help="particles per dimension in the simulations")
ap.add_argument("--data", default="data/", help="folder with the CCCP data files")
ap.add_argument("--dir", default=".", help="folder with the outputs of ./cmb 5")
ap.add_argument("--planck", nargs=2, type=float, default=[0.315, 0.811], help="OmegaM sigma8 to mark in the contour plot")
args = ap.parse_args()
f = lambda name: os.path.join(args.dir, name)
zcol = {0.0: 0, 0.5: 1, 1.0: 2, 2.0: 3}
colors = {0.0: "C0", 0.5: "C1", 1.0: "C2", 2.0: "C3"}

# ---------------------------------------------------------------- slices
if args.sims and all(os.path.exists(os.path.join(args.sims[0], f"slice_z{z:.2f}.bin")) for z in (49, 2, 0)):
    fig, axs = plt.subplots(1, 3, figsize=(15, 5))
    for ax, z in zip(axs, (49.0, 2.0, 0.0)):
        img = np.fromfile(os.path.join(args.sims[0], f"slice_z{z:.2f}.bin"), dtype=np.float32).reshape(512, 512)
        # Sum 2x2 pixels and smooth with a Gaussian of 0.7 pixels: the image is otherwise
        # as fine as the particle lattice, which shows up as a moire pattern at early times
        from scipy.ndimage import gaussian_filter
        img = gaussian_filter(img.reshape(256, 2, 256, 2).sum(axis=(1, 3)), 0.7, mode="wrap")
        rho = img/img.mean()
        ax.imshow(np.log10(np.maximum(rho, 1e-2)).T, origin="lower", cmap="magma", vmin=-1, vmax=2,
                  extent=[0, args.L, 0, args.L])
        ax.set_title(f"z = {z:g}"); ax.set_xlabel("x [Mpc/h]")
    axs[0].set_ylabel("y [Mpc/h]")
    fig.tight_layout(); fig.savefig("milestone5_slices.png", dpi=120); plt.close(fig)
    print("wrote milestone5_slices.png")

# ---------------------------------------------------------------- P(k)
if args.sims and os.path.exists(f("pk_halofit.txt")):
    hf = np.loadtxt(f("pk_halofit.txt"))
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(7, 8), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
    for z in (2.0, 1.0, 0.5, 0.0):
        files = [os.path.join(s, f"pk_z{z:.2f}.txt") for s in args.sims]
        files = [x for x in files if os.path.exists(x)]
        if not files: continue
        P = np.mean([np.loadtxt(x)[:, 1] for x in files], axis=0); k = np.loadtxt(files[0])[:, 0]
        # Only plot up to the particle Nyquist frequency: beyond it the particle discreteness
        # (and, at high z, the lattice of the initial conditions) dominates
        npart = args.npart
        keep = k < np.pi*npart/args.L
        P, k = P[keep], k[keep]
        i = zcol[z]; Pl, Ph = hf[:, 1 + 2*i], hf[:, 2 + 2*i]
        ax.loglog(hf[:, 0], Pl, "--", color=colors[z], lw=1)
        ax.loglog(hf[:, 0], Ph, "-", color=colors[z], lw=1, label=f"z = {z:g}")
        ax.loglog(k, P, "o", color=colors[z], ms=3)
        axr.semilogx(k, P/np.exp(np.interp(np.log(k), np.log(hf[:, 0]), np.log(Ph))), "o-", color=colors[z], ms=3, lw=0.8)
    ax.set_ylabel(r"$P(k)$ [(Mpc/h)$^3$]"); ax.set_xlim(0.01, 2); ax.set_ylim(1, 5e4); ax.legend()
    ax.set_title("points: simulation, solid: halofit, dashed: linear")
    axr.axhline(1, color="k", lw=0.5); axr.set_ylim(0.5, 1.5); axr.set_ylabel(r"$P_{\rm sim}/P_{\rm halofit}$")
    axr.set_xlabel(r"$k$ [h/Mpc]")
    fig.tight_layout(); fig.savefig("milestone5_pofk.png", dpi=120); plt.close(fig)
    print("wrote milestone5_pofk.png")

# ---------------------------------------------------------------- mass function
if args.sims and os.path.exists(f("massfunction_theory.txt")):
    T = np.loadtxt(f("massfunction_theory.txt"))
    edges = np.arange(12.9, 15.61, 0.2); cen = 0.5*(edges[1:] + edges[:-1])
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(7, 8), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
    for z in (0.0, 0.5, 1.0):
        files = [os.path.join(s, f"halos_z{z:.2f}.txt") for s in args.sims]
        files = [x for x in files if os.path.exists(x)]
        if not files: continue
        N = sum(np.histogram(np.log10(np.loadtxt(x)[:, 1]), edges)[0] for x in files).astype(float)
        V = args.L**3*len(files)
        dn = N/V/(0.2*np.log(10)); err = np.sqrt(np.maximum(N, 1))/V/(0.2*np.log(10))
        i = zcol[z]; ps, st = T[:, 3 + 2*i], T[:, 4 + 2*i]
        ax.loglog(T[:, 0], ps, "--", color=colors[z], lw=1)
        ax.loglog(T[:, 0], st, "-", color=colors[z], lw=1, label=f"z = {z:g}")
        ok = N > 0
        ax.errorbar(10**cen[ok], dn[ok], err[ok], fmt="o", color=colors[z], ms=3)
        stc = np.exp(np.interp(cen, np.log10(T[:, 0]), np.log(st)))
        axr.errorbar(10**cen[ok], dn[ok]/stc[ok], err[ok]/stc[ok], fmt="o-", color=colors[z], ms=3, lw=0.8)
        psc = np.exp(np.interp(cen, np.log10(T[:, 0]), np.log(ps)))
        axr.plot(10**cen, psc/stc, "--", color=colors[z], lw=1)
    ax.set_ylabel(r"$dn/d\ln M$ [(h/Mpc)$^3$]"); ax.set_ylim(1e-9, 1e-2); ax.legend()
    ax.set_title("points: FoF halos, solid: Sheth-Tormen, dashed: Press-Schechter")
    axr.axhline(1, color="k", lw=0.5); axr.set_ylim(0, 3); axr.set_ylabel("ratio to Sheth-Tormen")
    axr.set_xlabel(r"$M$ [$M_\odot/h$]"); axr.set_xlim(1e13, 3e15)
    fig.tight_layout(); fig.savefig("milestone5_massfunction.png", dpi=120); plt.close(fig)
    print("wrote milestone5_massfunction.png")

# ---------------------------------------------------------------- cluster fit
if os.path.exists(f("cluster_fit.txt")):
    G = np.loadtxt(f("cluster_fit.txt"))
    oms = np.unique(G[:, 0]); s8s = np.unique(G[:, 1])
    C = G[:, 2].reshape(len(oms), len(s8s))
    # the OmegaM grid is coarse (one Boltzmann run per value), so interpolate -2lnL
    # with a cubic spline along OmegaM before drawing contours
    from scipy.interpolate import CubicSpline
    omf = np.linspace(oms[0], oms[-1], 141)
    C = CubicSpline(oms, C, axis=0)(omf); oms = omf; C -= C.min()
    fig, axs = plt.subplots(1, 2, figsize=(13, 5))
    ax = axs[1]
    ax.contourf(oms, s8s, C.T, levels=[0, 2.30, 6.18], colors=["C0", "C9"], alpha=0.8)
    ax.contour(oms, s8s, C.T, levels=[2.30, 6.18], colors="k", linewidths=0.8)
    i, j = np.unravel_index(np.argmin(C), C.shape)
    ax.plot(oms[i], s8s[j], "k+", ms=10, label=fr"best fit $\Omega_M$ = {oms[i]:.2f}, $\sigma_8$ = {s8s[j]:.3f}")
    ax.plot(*args.planck, "r*", ms=12, label="Planck 2018 / Milestone IV")
    ax.set_xlabel(r"$\Omega_M$"); ax.set_ylabel(r"$\sigma_8$"); ax.legend(loc="upper right")
    # counts with the best fit, if the code wrote them
    ax = axs[0]
    cl = os.path.join(args.data, "cccp_lowz_clusters.txt")
    if os.path.exists(cl):
        M = np.loadtxt(cl, usecols=1)*1e14
        e = 10**np.arange(14.0, 15.41, 0.1); N = np.histogram(M, e)[0]
        # 68% Poisson intervals (Gehrels 1986 approximations), so the bars never go below zero
        Nc = np.maximum(N, 1)
        err_up = np.sqrt(N + 0.75) + 1
        err_lo = np.where(N > 0, N - N*(1 - 1/(9*Nc) - 1/(3*np.sqrt(Nc)))**3, 0)
        ax.errorbar(np.sqrt(e[1:]*e[:-1]), N, [err_lo, err_up], fmt="o", color="k", label="CCCP low-z")
        if os.path.exists(f("cluster_bestfit_counts.txt")):
            B = np.loadtxt(f("cluster_bestfit_counts.txt"))
            ax.step(B[:, 0], B[:, 1], where="mid", color="C0", label="best-fit Sheth-Tormen")
        ax.set_xscale("log"); ax.set_xlabel(r"$M_{500c}$ [$M_\odot/h$]"); ax.set_ylabel("clusters per 0.1 dex"); ax.legend()
    fig.tight_layout(); fig.savefig("milestone5_clusterfit.png", dpi=120); plt.close(fig)
    print("wrote milestone5_clusterfit.png")
