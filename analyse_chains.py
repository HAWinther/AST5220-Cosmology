#!/usr/bin/env python3
"""
Analyse MCMC chains written by run_mcmc (src/Likelihood.h).

Usage:
    python3 analyse_chains.py chains/chain_SN_*.txt [--burnin 0.3] [--plot triangle_SN.png]

Each file has a header line "# chi2 name1 name2 ..." and one row per MCMC step
(a rejected proposal repeats the current point, so every row counts once).
Give all the chains of ONE fit (e.g. chain_SN_0.txt ... chain_SN_3.txt); they
are combined after removing the burn-in, and compared with each other to check
convergence.

Prints, for each parameter: mean, standard deviation, median and the 68%
interval (16th-84th percentile), the Gelman-Rubin R-1 (needs 2 or more chains),
the autocorrelation time and the effective number of samples. Also prints the
best fit (lowest chi2) and the acceptance rate of each chain. Makes a triangle
plot with GetDist or corner if one of them is installed, otherwise a simple
version with matplotlib.

Derived parameters: compute them from the columns, e.g. for flat LCDM
OmegaLambda = 1 - OmegaM - OmegaK, and add them with add_derived() below.
"""
import sys
import argparse
import numpy as np


def read_chain(filename):
    with open(filename) as f:
        header = f.readline().strip()
    names = header.lstrip("#").split()[1:] if header.startswith("#") else None
    data = np.loadtxt(filename)
    chi2, params = data[:, 0], data[:, 1:]
    if names is None:
        names = ["p%d" % i for i in range(params.shape[1])]
    return names, chi2, params


def acceptance_rate(params):
    # A step was accepted if the point changed
    moved = np.any(np.diff(params, axis=0) != 0, axis=1)
    return moved.mean()


def autocorr_time(x, c=5.0):
    """Integrated autocorrelation time with an automatic window (Sokal), as in emcee."""
    x = np.asarray(x) - np.mean(x)
    n = len(x)
    if n < 10 or np.var(x) == 0:
        return np.nan
    f = np.fft.fft(x, n=2 * n)
    acf = np.fft.ifft(f * np.conjugate(f))[:n].real
    acf /= acf[0]
    taus = 2.0 * np.cumsum(acf) - 1.0
    window = np.arange(n) < c * taus
    m = np.argmin(window) if not window.all() else n - 1
    return taus[m]


def gelman_rubin(chains):
    """R for one parameter from a list of 1D chains (equal length)."""
    n = min(len(c) for c in chains)
    chains = np.array([c[-n:] for c in chains])
    W = np.mean(np.var(chains, axis=1, ddof=1))
    B = n * np.var(np.mean(chains, axis=1), ddof=1)
    V = (n - 1) / n * W + B / n
    return np.sqrt(V / W)


def add_derived(names, samples):
    """Add derived parameters here. Example: OmegaLambda from OmegaM and OmegaK."""
    extra_names, extra = [], []
    if "OmegaM" in names and "OmegaK" in names:
        om, ok = samples[:, names.index("OmegaM")], samples[:, names.index("OmegaK")]
        extra_names.append("OmegaLambda")
        extra.append(1.0 - om - ok)          # radiation (~1e-4) neglected
    if "h" in names:
        extra_names.append("H0")
        extra.append(100.0 * samples[:, names.index("h")])
    if extra:
        samples = np.column_stack([samples] + extra)
    return names + extra_names, samples


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+")
    ap.add_argument("--burnin", type=float, default=0.3, help="fraction of each chain to discard (default 0.3)")
    ap.add_argument("--plot", default=None, help="filename for the triangle plot (e.g. triangle.png)")
    args = ap.parse_args()

    names, all_chi2, chains = None, [], []
    for fn in args.files:
        nm, chi2, p = read_chain(fn)
        if names is None:
            names = nm
        elif nm != names:
            sys.exit("Chains have different parameters: %s vs %s" % (names, nm))
        nburn = int(args.burnin * len(chi2))
        print("%-40s %6d steps, acceptance %.2f, burn-in %d" % (fn, len(chi2), acceptance_rate(p), nburn))
        all_chi2.append(chi2[nburn:])
        chains.append(p[nburn:])

    chi2 = np.concatenate(all_chi2)
    samples = np.concatenate(chains)
    ibest = np.argmin(chi2)
    print("\nBest fit (lowest chi2 in the chains): chi2 = %.3f" % chi2[ibest])
    for i, n in enumerate(names):
        print("   %-12s = %.5g" % (n, samples[ibest, i]))

    print("\n%-12s %11s %11s %11s %25s %8s %8s %8s" % ("parameter", "mean", "std", "median", "68% interval", "R-1", "tau", "N_eff"))
    for i, n in enumerate(names):
        x = samples[:, i]
        lo, med, hi = np.percentile(x, [16, 50, 84])
        R = gelman_rubin([c[:, i] for c in chains]) - 1 if len(chains) > 1 else np.nan
        tau = np.mean([autocorr_time(c[:, i]) for c in chains])
        neff = len(x) / tau if tau > 0 else np.nan
        print("%-12s %11.5g %11.5g %11.5g   [%10.5g, %10.5g] %8.4f %8.1f %8.0f" % (n, x.mean(), x.std(), med, lo, hi, R, tau, neff))
    if len(chains) < 2:
        print("(Run 2 or more chains to get the Gelman-Rubin R-1; aim for R-1 < 0.01)")

    dnames, dsamples = add_derived(names, samples)
    if len(dnames) > len(names):
        print("\nDerived parameters:")
        for i in range(len(names), len(dnames)):
            x = dsamples[:, i]
            lo, med, hi = np.percentile(x, [16, 50, 84])
            print("%-12s mean %.5g  std %.5g  68%% interval [%.5g, %.5g]" % (dnames[i], x.mean(), x.std(), lo, hi))

    if args.plot:
        triangle_plot(names, samples, args.plot)


def triangle_plot(names, samples, filename):
    try:
        from getdist import MCSamples, plots
        s = MCSamples(samples=samples, names=names, labels=names)
        g = plots.get_subplot_plotter()
        g.triangle_plot(s, filled=True)
        g.export(filename)
        print("\nWrote %s (GetDist)" % filename)
        return
    except ImportError:
        pass
    try:
        import corner
        fig = corner.corner(samples, labels=names, levels=(0.68, 0.95), show_titles=True)
        fig.savefig(filename)
        print("\nWrote %s (corner)" % filename)
        return
    except ImportError:
        pass
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = len(names)
    fig, axes = plt.subplots(d, d, figsize=(2.5 * d, 2.5 * d))
    axes = np.atleast_2d(axes)
    for i in range(d):
        for j in range(d):
            ax = axes[i, j]
            if j > i:
                ax.axis("off")
            elif i == j:
                ax.hist(samples[:, i], bins=50, histtype="step", density=True)
            else:
                # 68% and 95% contours of the 2D histogram
                H, xe, ye = np.histogram2d(samples[:, j], samples[:, i], bins=30)
                # light smoothing (1-2-1 kernel in each direction) to reduce noise
                k = np.array([1.0, 2.0, 1.0]) / 4.0
                H = np.apply_along_axis(lambda r: np.convolve(r, k, mode="same"), 0, H)
                H = np.apply_along_axis(lambda r: np.convolve(r, k, mode="same"), 1, H)
                Hs = np.sort(H.ravel())[::-1]
                cum = np.cumsum(Hs) / Hs.sum()
                levels = sorted(Hs[np.searchsorted(cum, [0.95, 0.68])])
                xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
                ax.contour(xc, yc, H.T, levels=levels + [H.max() + 1])
            if i == d - 1:
                ax.set_xlabel(names[j])
            if j == 0 and i > 0:
                ax.set_ylabel(names[i])
    fig.tight_layout()
    fig.savefig(filename)
    print("\nWrote %s (matplotlib; install getdist or corner for nicer plots)" % filename)


if __name__ == "__main__":
    main()
