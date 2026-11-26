#!/usr/bin/env python3
"""Make every data figure of the SIDM write-up ("MilkyWay@home SIDM Method").

    python3 make_sidm_figures.py --data DATA --rate-runs RATE --long-runs LONG --out figures

Each figure is written as PNG and PDF (change with --formats). --only picks
figures by name, e.g. --only core_formation,orbit_runs. A figure whose inputs
are missing is skipped with a message; the rest still run.

Figures (number in the document, name, inputs)
    4   density_estimator   DATA/box_rate.txt (+ a KD-tree Monte Carlo done here)
    6   probability         none (analytic)
    7   pair_isotropy       DATA/pair_angles.txt
    8   halo_draws          DATA/halo_draws.txt
    9   halo_partners       DATA/halo_partners.txt
    10  thermalization      DATA/thermal_mean.txt, DATA/thermal_speeds.txt
    11  halo_energy         DATA/halo_deltaE.txt
    12  halo_rate           DATA/halo_rate.txt
    13  beta_laws           DATA/jeans_profiles.txt
    15  jeans_profiles      DATA/jeans_profiles.txt
    16  jeans_map           DATA/jeans_map.txt
    17  jeans_accuracy      DATA/jeans_error.txt, DATA/jeans_angle.txt
    20  dwarf_rate          RATE/{full_h1_k16,full_h1_k32,full_h1_k64,full_h01_k32}/out.out
    21  dwarf_neighbors     same as dwarf_rate
    22  core_formation      RATE/full_h1_k32/out.out (initial), LONG/{iso_cdm,iso_sidm}/out.out
    23  orbit_runs          LONG/{mw_cdm,mw_halo,mw_sidm}/out.out
The other seven figures of the document (1, 2, 3, 5, 14, 18, 19) are diagrams
drawn directly in the page, not data plots.

Where the inputs come from
    DATA is written by sidm_figure_data.c (next to this script), a small C
    program that links libnbody from the sidm branch and calls the SIDM
    functions directly (nbSidmNeighbors, nbSidmDrawHaloVelocity,
    nbSidmHaloKick, nbSidmJeansBuildSized, nbSidmJeansLookup, nbSidmBeta).
    Build it with the same compile and link flags as nbody/tests/sidm_test,
    then run:   sidm_figure_data DATA     (or name groups: jeans halo thermal box pair halorate)

    RATE and LONG are milkyway_nbody body outputs (out.out) of
    nbody/sample_workunits/for_developers.lua with 50,000 dark-matter bodies
    (totalBodies = 50000, totalLightBodies = 0), run as
        milkyway_nbody -f WU.lua -o out.out -z out.hist -n 1 -e 54231651 \
            -i T 1.0 0.2 0.054054 4.5 0.000136345
    RATE: T = 0.001, run_null_potential = true, UseSIDM = true,
          SIDM_cross_section = 1.0, and
              full_h1_k16 / full_h1_k32 / full_h1_k64:  SIDM_interaction_radius = 1.0,
                                                        SIDM_neighbors = 16 / 32 / 64
              full_h01_k32:                             SIDM_interaction_radius = 0.1, SIDM_neighbors = 32
    LONG: T = 1.0, SIDM_neighbors = 32, and
              iso_cdm / iso_sidm:  run_null_potential = true,  UseSIDM = false / true,
                                   SIDM_cross_section = 50.0, SIDM_interaction_radius = 0.1
              mw_cdm / mw_sidm:    run_null_potential = false, UseSIDM = false / true,
                                   SIDM_cross_section = 10.0, SIDM_interaction_radius = 0.1
              mw_halo:             as mw_sidm with SIDM_interaction_radius = 1e-6 (no neighbors)

Units: kpc, Gyr, SMU (222,288.47 Msun), G = 1; 1 kpc/Gyr = 0.977792 km/s;
1 cm^2/g = 4.6423e-5 kpc^2/SMU. Needs numpy, scipy and matplotlib.
"""
import argparse
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from scipy import integrate, spatial  # noqa: E402

KMS = 0.977792                 # km/s per kpc/Gyr
KAPPA1 = 4.6423e-5             # 1 cm^2/g in kpc^2/SMU (NBODY_CM2_PER_G_TO_KPC2_PER_SMU)

# ---------------------------------------------------------------- style
INK, INK2, GRID, PAPER = "#16181d", "#545b67", "#e2e5ea", "#ffffff"
S1, S2, S3, S4 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"      # categorical
Q1, Q2, Q3, Q4 = "#104281", "#256abf", "#5598e7", "#86b6ef"      # ordered (dark to light)

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9.5, "mathtext.fontset": "cm",
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 9.5, "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlecolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "grid.color": GRID, "grid.linewidth": 0.6,
    "legend.frameon": False, "legend.fontsize": 8.5, "legend.labelcolor": INK,
    "lines.linewidth": 1.8, "text.color": INK,
    "savefig.facecolor": "white", "figure.facecolor": "white",
})

ARGS = None
rng = np.random.default_rng(20261119)


class Missing(Exception):
    pass


def need(path):
    if not os.path.exists(path):
        raise Missing(path)
    return path


def data(name):
    return need(os.path.join(ARGS.data, name))


def loadtxt(name, **kw):
    return np.loadtxt(data(name), **kw)


def new(nrows=1, ncols=1, w=7.0, h=3.0, **kw):
    fig, axes = plt.subplots(nrows, ncols, figsize=(w, h), layout="constrained", **kw)
    fig.get_layout_engine().set(w_pad=0.06, h_pad=0.06, wspace=0.08)
    return fig, axes


def style(ax, grid="y"):
    if grid:
        ax.grid(True, axis=grid, which="major")
        ax.set_axisbelow(True)
    ax.tick_params(which="both", direction="out")


def save(fig, name):
    os.makedirs(ARGS.out, exist_ok=True)
    for ext in ARGS.formats:
        fig.savefig(os.path.join(ARGS.out, f"{name}.{ext}"), dpi=ARGS.dpi)
    plt.close(fig)
    print(f"  wrote {name}.{{{','.join(ARGS.formats)}}}")


def maxwell(v, s=1.0):
    return np.sqrt(2 / np.pi) * v**2 / s**3 * np.exp(-0.5 * v**2 / s**2)


# ================================================================ chapter 3: the step
def fig_density_estimator():
    """Bias of the k-nearest-neighbor density and the box rate through the code."""
    d = loadtxt("box_rate.txt")   # k h/r_k interior scatters rate/exact se mean_found frac_full
    fig, (a, b) = new(1, 2, h=3.0)
    ks = np.array([2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128])
    n = 200000
    pts = rng.random((n, 3)) * np.cbrt(n)                   # unit-density Poisson box
    tree = spatial.cKDTree(pts, boxsize=np.cbrt(n))
    dist, _ = tree.query(pts[:20000], k=ks.max() + 1)       # column 0 is the point itself
    naive = [np.mean(k / (4 / 3 * np.pi * dist[:, k] ** 3)) for k in ks]
    corr = [np.mean((k - 1) / (4 / 3 * np.pi * dist[:, k] ** 3)) for k in ks]
    kk = np.linspace(2, 128, 400)
    a.plot(kk, kk / (kk - 1), color=S2, lw=1.6, label=r"$k$ masses / $V_k$  (mean $=k/(k-1)$)")
    a.plot(kk, np.ones_like(kk), color=S1, lw=1.6, label=r"$(k-1)$ masses / $V_k$  (mean $=1$)")
    a.plot(ks, naive, "o", ms=4.5, color=S2, mec=PAPER, mew=1)
    a.plot(ks, corr, "o", ms=4.5, color=S1, mec=PAPER, mew=1)
    a.set_xscale("log", base=2)
    a.set_xticks([2, 4, 8, 16, 32, 64, 128], ["2", "4", "8", "16", "32", "64", "128"])
    a.set_ylim(0.95, 2.05)
    a.set_xlabel("neighbors in the list, $k$")
    a.set_ylabel("mean estimate / true density")
    a.set_title("a  Sphere stretched to the k-th neighbor")
    a.legend(loc="upper right")
    style(a)
    full, short = d[d[:, 1] > 1.5], d[d[:, 1] < 1.5]
    k = full[:, 0]
    b.axhspan(0.95, 1.05, color=GRID, alpha=0.5, lw=0)
    b.axhline(1.0, color=INK2, lw=0.8)
    b.errorbar(k, full[:, 4], yerr=full[:, 5], fmt="o", ms=5, color=S1, mec=PAPER, mew=1, capsize=0,
               elinewidth=1.4, label="code, full lists (corrected)")
    b.plot(k, full[:, 4] * k / (k - 1), "s", ms=4.5, color=S2, mec=PAPER, mew=1,
           label=r"same, without the $(k-1)/k$ factor")
    b.errorbar(short[:, 0] * np.array([0.92, 1.0, 1.08])[: len(short)], short[:, 4], yerr=short[:, 5],
               fmt="D", ms=4.5, color=S3, mec=PAPER, mew=1, capsize=0, elinewidth=1.4,
               label="code, short lists (fixed sphere $h$)")
    b.set_xscale("log", base=2)
    b.set_xticks([4, 8, 16, 32, 64, 128], ["4", "8", "16", "32", "64", "128"])
    b.set_xlim(3, 180)
    b.set_ylim(0.9, 1.42)
    b.set_xlabel("neighbors in the list, $k$")
    b.set_ylabel(r"measured rate / $\kappa\rho\langle|\Delta v|\rangle$")
    b.set_title("b  Scatter rate in a uniform box")
    b.legend(loc="upper right")
    style(b)
    save(fig, "density_estimator")


def fig_probability():
    """P = 1 - exp(-S) against S, and the share of scatters the one-per-step rule loses."""
    fig, (a, b) = new(1, 2, h=2.9)
    S = np.geomspace(1e-3, 3, 400)
    P = 1 - np.exp(-S)
    a.plot(S, S, color=S2, lw=1.6, ls=(0, (4, 2)), label="expected scatters $S$")
    a.plot(S, P, color=S1, lw=1.8, label=r"$P = 1-e^{-S}$ (at least one)")
    a.axhline(0.1, color=INK2, lw=0.8, ls=":")
    a.text(1.2e-3, 0.115, "warning level $P = 0.1$", color=INK2, fontsize=8)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_ylim(1e-3, 3)
    a.set_xlabel("expected scatters in the step, $S$")
    a.set_ylabel("probability")
    a.set_title("a  One scatter per particle per step")
    a.legend(loc="upper left")
    style(a, "both")
    b.plot(P, 100 * (1 - P / S), color=S1)
    b.axvline(0.1, color=INK2, lw=0.8, ls=":")
    b.set_xlim(0, 0.5)
    b.set_ylim(0, 32)
    b.set_xlabel("scatter probability $P$")
    b.set_ylabel(r"scatters lost, $1-P/S$  (%)")
    b.set_title("b  Cost of a long step")
    b.text(0.105, 1.5, "5% lost at $P = 0.1$", color=INK2, fontsize=8)
    style(b)
    save(fig, "probability")


def fig_pair_isotropy():
    """Scattering angle of pair scatters through nbSidmNeighbors."""
    c = loadtxt("pair_angles.txt")
    fig, a = new(1, 1, w=4.6, h=2.6)
    h, e = np.histogram(c, bins=np.linspace(-1, 1, 21), density=True)
    mid = 0.5 * (e[1:] + e[:-1])
    a.bar(mid, h, width=(e[1] - e[0]) * 0.86, color=S1, alpha=0.85, lw=0)
    a.axhline(0.5, color=S2, lw=1.6, label="isotropic: $1/2$")
    a.set_xlabel(r"$\cos\chi$ (angle between relative velocity before and after)")
    a.set_ylabel("probability density")
    a.set_ylim(0, 0.62)
    a.set_title(f"Pair scatters through the SIDM step ({len(c):,} scatters)")
    a.legend(loc="lower right")
    style(a)
    save(fig, "pair_isotropy")
    print(f"    <cos chi> = {c.mean():+.4f}, var = {c.var():.4f} (isotropic: 0, 1/3)")


# ================================================================ chapter 4: the halo channel
def fig_halo_draws():
    """Halo velocity draws at R = 30 kpc against Gaussians of the grid's widths."""
    with open(data("halo_draws.txt")) as f:
        head = f.readline().split()
    sr, st = float(head[2]), float(head[4])                # kpc/Gyr
    d = loadtxt("halo_draws.txt")                            # u_r u_theta u_phi
    fig, axs = new(1, 3, h=2.6, sharey=True)
    names = [r"$u_r$ (along $\hat r$)", r"$u_\theta$", r"$u_\phi$"]
    sig, cols = [sr, st, st], [S1, S3, S3]
    x = np.linspace(-4.5 * sr, 4.5 * sr, 400)
    for i, a in enumerate(axs):
        h, e = np.histogram(d[:, i], bins=np.linspace(-4.5 * sr, 4.5 * sr, 61), density=True)
        mid = 0.5 * (e[1:] + e[:-1])
        a.bar(mid * KMS, h / KMS, width=(e[1] - e[0]) * KMS * 0.86, color=cols[i], alpha=0.8, lw=0)
        g = np.exp(-0.5 * (x / sig[i]) ** 2) / (np.sqrt(2 * np.pi) * sig[i])
        a.plot(x * KMS, g / KMS, color=INK, lw=1.2)
        a.set_xlabel(names[i] + "  (km/s)")
        a.set_title("abc"[i] + f"  width {np.std(d[:, i]) * KMS:.1f} (want {sig[i] * KMS:.1f}) km/s", fontsize=8.2)
        a.set_xlim(-450, 450)
        style(a, None)
    axs[0].set_ylabel("probability density (per km/s)")
    save(fig, "halo_draws")


def fig_halo_partners():
    """Which partners the halo channel picks for a particle at rest, and the speed after one kick."""
    d = loadtxt("halo_partners.txt")                         # |u| accepted, |v'| after the kick
    k = 0.02
    fig, (a, b) = new(1, 2, h=2.8)
    u = np.linspace(0, 5.5, 400)
    wgt = maxwell(u) * (1 - np.exp(-k * u))
    wgt /= np.trapezoid(wgt, u)
    theory = np.trapezoid(wgt * u, u)
    h, e = np.histogram(d[:, 0], bins=np.linspace(0, 5.5, 45), density=True)
    mid = 0.5 * (e[1:] + e[:-1])
    a.bar(mid, h, width=(e[1] - e[0]) * 0.86, color=S1, alpha=0.8, lw=0, label="chosen partners (code)")
    a.plot(u, maxwell(u), color=S2, lw=1.6, ls=(0, (4, 2)), label=r"all draws $f(u)$")
    a.plot(u, wgt, color=INK, lw=1.3, label=r"$\propto f(u)\,(1-e^{-k|v-u|})$")
    a.set_xlabel(r"partner speed $|u|/\sigma$ (particle at rest)")
    a.set_ylabel("probability density")
    a.set_title(rf"a  Mean $|v-u|$ = {d[:, 0].mean():.3f}$\sigma$ (theory {theory:.3f})")
    a.legend(loc="upper right")
    style(a, None)
    m = rng.choice(d[:, 0], 400000) * np.sqrt(rng.random(400000))   # |v'|^2 uniform on [0, u^2]
    h2, e2 = np.histogram(d[:, 1], bins=np.linspace(0, 4.5, 41), density=True)
    hm, _ = np.histogram(m, bins=e2, density=True)
    mid2 = 0.5 * (e2[1:] + e2[:-1])
    b.bar(mid2, h2, width=(e2[1] - e2[0]) * 0.86, color=S3, alpha=0.8, lw=0, label="after one kick (code)")
    b.plot(mid2, hm, color=INK, lw=1.3, label=r"$|v'|^2$ uniform on $[0,u^2]$")
    b.set_xlabel(r"speed after the kick $|v'|/\sigma$")
    b.set_title(rf"b  $\langle|v'|^2\rangle$ = {np.mean(d[:, 1] ** 2):.3f}$\sigma^2$ (theory {np.mean(m**2):.3f})")
    b.legend(loc="upper right")
    style(b, None)
    save(fig, "halo_partners")


def fig_thermalization():
    """Particles kicked only by an isotropic halo: the code, a fresh draw, and a rate that ignores |v - u|."""
    t = loadtxt("thermal_mean.txt")                          # variant start step mean_v2 mean_kicks
    sp = loadtxt("thermal_speeds.txt")                       # variant start speed
    fig, (a, b) = new(1, 2, h=2.9, gridspec_kw={"width_ratios": [1.35, 1]})
    lab = {0: "same $u$ (the code)", 1: "fresh $u$ for the kick", 2: "rate ignores $|v-u|$"}
    col = {0: S1, 1: S2, 2: S3}
    for var in (0, 1, 2):
        for s in (0, 1):
            m = (t[:, 0] == var) & (t[:, 1] == s)
            a.plot(t[m, 4], t[m, 3], color=col[var], lw=1.6 if var == 0 else 1.3,
                   ls="-" if var != 2 else (0, (4, 2)), label=lab[var] if s == 0 else None)
    a.axhline(3, color=INK2, lw=0.8, ls=":")
    a.text(39, 3.35, r"$3\sigma^2$ (halo)", color=INK2, fontsize=8, ha="right")
    a.set_xlim(0, 40)
    a.set_ylim(0, 16.5)
    a.set_xlabel("halo kicks per particle (mean)")
    a.set_ylabel(r"$\langle|v|^2\rangle/\sigma^2$")
    a.set_title(r"a  Start at rest or at $4\sigma$")
    a.legend(loc="upper right")
    style(a)
    vv = np.linspace(0, 5, 300)
    for var in (0, 1):
        s = sp[sp[:, 0] == var, 2]
        h, e = np.histogram(s, bins=np.linspace(0, 5, 41), density=True)
        b.plot(0.5 * (e[1:] + e[:-1]), h, "o" if var == 0 else "s", ms=3.6, color=col[var], mec=PAPER, mew=0.8,
               label=lab[var] + rf", $\langle v^2\rangle$={np.mean(s**2):.2f}")
    b.plot(vv, maxwell(vv), color=INK, lw=1.2, label=r"Maxwell, $\sigma = 1$")
    b.set_xlabel(r"speed $|v|/\sigma$ after 3000 steps")
    b.set_title("b  Final speed distribution")
    b.legend(loc="upper right", fontsize=7.2)
    b.set_ylim(0, 0.92)
    style(b, None)
    save(fig, "thermalization")
    for var in (0, 1, 2):
        s = sp[sp[:, 0] == var, 2]
        print(f"    variant {var}: <v^2> = {np.mean(s**2):.3f}, kurtosis {np.mean(s**4) / np.mean(s**2)**2:.3f} (Maxwell 3, 5/3)")


def weighted_u2(v, k=0.02, n=400, m=200):
    """<u^2> over u ~ N(0,1)^3 weighted by the acceptance 1 - exp(-k|v - u|)."""
    uu = np.linspace(0, 7, n)[1:]
    mu = np.linspace(-1, 1, m)
    U, MU = np.meshgrid(uu, mu, indexing="ij")
    rel = np.sqrt(v**2 + U**2 - 2 * v * U * MU)
    f = U**2 * np.exp(-0.5 * U**2) * (1 - np.exp(-k * rel))
    return np.trapezoid(np.trapezoid(f * U**2, mu, axis=1), uu) / np.trapezoid(np.trapezoid(f, mu, axis=1), uu)


def fig_halo_energy():
    """Mean energy lost per halo kick against the particle's speed."""
    d = loadtxt("halo_deltaE.txt")                           # speed mean_dE se_dE kicks
    v = np.linspace(0, 6, 121)
    th = np.array([0.25 * (x**2 - weighted_u2(x)) for x in v])
    cross = v[np.argmin(np.abs(th))]
    fig, a = new(1, 1, w=5.4, h=2.9)
    a.axhline(0, color=INK2, lw=0.8)
    a.plot(v, th, color=INK, lw=1.3, label=r"$\frac{1}{4}\left(v^2-\langle u^2\rangle_w\right)$")
    a.errorbar(d[:, 0], d[:, 1], yerr=d[:, 2], fmt="o", ms=4.5, color=S1, mec=PAPER, mew=1, label="code (mean of kicks)")
    a.axvline(np.sqrt(3), color=S3, lw=1, ls=":")
    a.text(np.sqrt(3) - 0.06, 6.2, r"$\sqrt{3}\,\sigma$ (thermal)", color=INK2, fontsize=8, ha="right")
    a.set_xlabel(r"particle speed $|v|/\sigma$")
    a.set_ylabel(r"energy lost per kick, $\Delta E/(m\sigma^2)$")
    a.set_title(f"Halo kicks heat slow particles and cool fast ones (zero at {cross:.2f}σ)")
    a.legend(loc="upper left")
    style(a)
    save(fig, "halo_energy")


def fig_halo_rate():
    """Halo scatters counted through nbSidmNeighbors against the expected rate, Milky Way potential."""
    d = loadtxt("halo_rate.txt")   # r v_circ sigma_r sigma_t rho expected_P hits steps dE_sum
    r, P, hits, steps = d[:, 0], d[:, 5], d[:, 6], d[:, 7]
    dt = 2e-3
    fig, (a, b) = new(1, 2, h=2.9)
    order = np.argsort(r)
    a.plot(r[order], -np.log1p(-P[order]) / dt, color=INK, lw=1.0, alpha=0.6,
           label=r"$\kappa\rho_h\langle|v-u|\rangle$ per particle")
    edges = np.geomspace(3, 300, 13)
    rc, obs, err, ratio, rerr = [], [], [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (r >= lo) & (r < hi)
        e, o = P[m].sum() * steps[m][0], hits[m].sum()
        rate_e = -np.log1p(-P[m].mean()) / dt
        rc.append(np.sqrt(lo * hi))
        obs.append(rate_e * o / e)
        err.append(rate_e * np.sqrt(o) / e)
        ratio.append(o / e)
        rerr.append(np.sqrt(o) / e)
    a.errorbar(rc, obs, yerr=err, fmt="o", ms=4.5, color=S1, mec=PAPER, mew=1, label="halo scatters counted (code)")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("galactocentric radius (kpc)")
    a.set_ylabel("halo scatter rate (1/Gyr)")
    a.set_title(r"a  $\sigma/m = 50$ cm$^2$/g, circular orbits")
    a.legend(loc="lower left")
    style(a, "both")
    b.axhspan(0.98, 1.02, color=GRID, alpha=0.5, lw=0)
    b.axhline(1, color=INK2, lw=0.8)
    b.errorbar(rc, ratio, yerr=rerr, fmt="o", ms=4.5, color=S1, mec=PAPER, mew=1)
    b.set_xscale("log")
    b.set_ylim(0.8, 1.2)
    b.set_xlabel("galactocentric radius (kpc)")
    b.set_ylabel("counted / expected")
    b.set_title(f"b  {int(hits.sum()):,} scatters, {int(steps[0]):,} steps")
    style(b)
    save(fig, "halo_rate")


# ================================================================ chapter 5: the Jeans grid
PROFILE_COLS = dict(r=0, sr0=1, sr30=2, sr60=3, sr90=4, st90=5, srH=6, stH=7, srZ=8, iso90=9, iso0=10, srN=11,
                    lokas=12, betaL=13, betaH=14, rho=15, gamma=16)


def profiles():
    P = loadtxt("jeans_profiles.txt")
    return lambda name: P[:, PROFILE_COLS[name]]


def fig_beta_laws():
    """The Milky Way NFW halo, its slope, and the three anisotropy laws on it."""
    c = profiles()
    r = c("r")
    fig, (a, b) = new(1, 2, h=2.8)
    a.plot(r, c("rho"), color=S1)
    a.set_xscale("log")
    a.set_yscale("log")
    a.axvline(16, color=INK2, lw=0.8, ls=":")
    a.text(17.5, 3e3, "$r_s = 16$ kpc", color=INK2, fontsize=8)
    a.set_xlabel("radius (kpc)")
    a.set_ylabel(r"$\rho_h$ (SMU kpc$^{-3}$)")
    a.set_title(r"a  Milky Way NFW halo, slope $\gamma$ from $-1$ to $-3$")
    style(a, "both")
    a2 = a.twinx()
    a2.plot(r, c("gamma"), color=S2, lw=1.4, ls=(0, (4, 2)))
    a2.set_ylim(-3.2, -0.8)
    a2.set_ylabel(r"$\gamma = d\ln\rho/d\ln r$ (dashed)", color=INK)
    a2.spines["right"].set_visible(True)
    a2.tick_params(colors=INK2)
    b.plot(r, c("betaL"), color=S1, label="ludlow (default)")
    b.plot(r, c("betaH"), color=S2, label="hansen-stadel")
    b.plot(r, 0 * r, color=S3, label="zero")
    b.set_xscale("log")
    b.set_ylim(-0.03, 0.5)
    b.set_xlabel("radius (kpc)")
    b.set_ylabel(r"anisotropy $\beta = 1-\sigma_t^2/\sigma_r^2$")
    b.set_title(r"b  $\beta(\gamma(r))$ for the three laws")
    b.legend(loc="upper left")
    style(b)
    save(fig, "beta_laws")


def fig_jeans_profiles():
    """sigma_r from the grid on four rays, and in the plane for each option."""
    c = profiles()
    r = c("r")
    fig, (a, b) = new(1, 2, h=3.1)
    for name, col, lab in (("sr0", Q4, r"$\sigma_r$, $\theta = 0^\circ$ (pole)"), ("sr30", Q3, r"$\theta = 30^\circ$"),
                           ("sr60", Q2, r"$\theta = 60^\circ$"), ("sr90", Q1, r"$\theta = 90^\circ$ (disk plane)")):
        a.plot(r, c(name), color=col, lw=1.6, label=lab)
    a.plot(r, c("st90"), color=S2, lw=1.5, ls=(0, (4, 2)), label=r"$\sigma_t$, disk plane")
    a.set_xscale("log")
    a.set_xlim(0.1, 400)
    a.set_ylim(0, 250)
    a.set_xlabel("radius (kpc)")
    a.set_ylabel("velocity dispersion (km/s)")
    a.set_title("a  Jeans grid, ludlow anisotropy")
    a.legend(loc="lower left", fontsize=7.8)
    style(a)
    b.plot(r, c("sr90"), color=S1, lw=1.7, label="jeans, ludlow")
    b.plot(r, c("srH"), color=S2, lw=1.5, label="jeans, hansen-stadel")
    b.plot(r, c("srZ"), color=S3, lw=1.5, label="jeans, zero")
    b.plot(r, c("iso90"), color=INK, lw=1.2, ls=(0, (4, 2)), label=r"isothermal $\sqrt{rg/2}$")
    b.set_xscale("log")
    b.set_xlim(0.1, 400)
    b.set_ylim(0, 250)
    b.set_xlabel("radius in the disk plane (kpc)")
    b.set_title(r"b  $\sigma_r$ by option")
    b.legend(loc="lower left", fontsize=7.8)
    style(b)
    save(fig, "jeans_profiles")


def fig_jeans_map():
    """sigma_r over the meridional plane from nbSidmJeansLookup."""
    d = loadtxt("jeans_map.txt")                             # R z sigma_r(km/s)
    n = int(round(np.sqrt(len(d))))
    R, Z, S = (d[:, i].reshape(n, n) for i in range(3))
    fig, a = new(1, 1, w=5.6, h=3.9)
    cmap = LinearSegmentedColormap.from_list("blues", ["#d6e6fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
    im = a.imshow(S.T, origin="lower", extent=[0, 60, 0, 60], cmap=cmap, aspect="equal", interpolation="bilinear",
                  vmin=100, vmax=250)
    cs = a.contour(R, Z, S, levels=[110, 120, 130, 140, 150, 160, 170, 180, 200, 220], colors=[PAPER], linewidths=0.7)
    a.clabel(cs, fmt="%d", fontsize=7, colors=[PAPER])
    cb = fig.colorbar(im, ax=a, shrink=0.85, pad=0.02)
    cb.set_label(r"$\sigma_r$ (km/s)", color=INK)
    cb.ax.tick_params(colors=INK2)
    cb.outline.set_edgecolor(INK2)
    a.set_xlabel(r"cylindrical radius $R$ (kpc)")
    a.set_ylabel(r"height $z$ (kpc)")
    a.set_title(r"Halo $\sigma_r$ around the Milky Way (grid lookup)")
    save(fig, "jeans_map")


def fig_jeans_accuracy():
    """Grid error: the radial step against its trapezoid formula, and the angle step near the disk."""
    e = loadtxt("jeans_error.txt")       # r theta ref err(3 row counts) errNFW K
    g = loadtxt("jeans_angle.txt")       # latitude ref err(3 ray counts), r = 15 kpc
    with open(data("jeans_error.txt")) as fh:
        rows = [int(w[3:]) for w in fh.readline().split() if w[:3] == "err" and w[3:].isdigit()]
    with open(data("jeans_angle.txt")) as fh:
        rays = [int(w[3:]) for w in fh.readline().split() if w[:3] == "err" and w[3:].isdigit()]
    plane = e[e[:, 1] == 90.0]
    rr = plane[:, 0]
    lnspan = np.log(rr.max() / 0.1)       # table from 0.1 kpc to the edge
    fig, (a, b) = new(1, 2, h=3.0)
    for k, n, col in ((3, rows[0], Q3), (4, rows[1], Q2), (5, rows[2], Q1)):
        a.plot(rr, 100 * np.abs(plane[:, k]), color=col, lw=1.5 if k == 4 else 1.1,
               label=f"{n} rows" + (" (default)" if k == 4 else ""))
    d = lnspan / (rows[1] - 1)
    a.plot(rr, 100 * d * d / 24 * plane[:, 7], color=S2, lw=1.3, ls=(0, (4, 2)),
           label=r"$(\Delta^2/24)\,K$, default step")
    a.axhline(0.01, color=INK2, lw=0.8, ls=":")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlim(0.5, rr.max())
    a.set_ylim(2e-5, 0.2)
    a.set_xlabel("radius in the disk plane (kpc)")
    a.set_ylabel(r"$|\sigma_{\rm grid}/\sigma_{\rm ref}-1|$ (%)")
    a.set_title("a  Radial step against the trapezoid formula")
    a.legend(loc="upper left", fontsize=7.8)
    style(a, "both")
    for k, n, col in ((2, rays[0], Q3), (3, rays[1], Q2), (4, rays[2], Q1)):
        b.plot(g[:, 0], 100 * g[:, k], color=col, lw=1.5 if k == 3 else 1.1,
               label=f"{n} rays ({90 / (n - 1):g}\u00b0)" + (" default" if k == 3 else ""))
    for y in (-0.01, 0.01):
        b.axhline(y, color=INK2, lw=0.8, ls=":")
    b.axhline(0.0, color=INK2, lw=0.6)
    b.set_xlim(0, g[:, 0].max())
    b.set_xlabel("latitude above the disk plane at 15 kpc (deg)")
    b.set_ylabel(r"$\sigma_{\rm grid}/\sigma_{\rm ref}-1$ (%)")
    b.set_title("b  Angle step just above the disk")
    b.legend(loc="lower right", fontsize=7.8)
    style(b, "y")
    save(fig, "jeans_accuracy")


# ================================================================ chapter 7: full runs
# The sample dwarf (positional args 0.2 0.054054 4.5 0.000136345): NFW dark matter with
# the mixed-dwarf exponential cutoff beyond 10 kpc, plus a Plummer baryon potential.
DT_RATE = 0.001 / 4                     # time step of the 0.001 Gyr rate runs
mass_l, light_mass_ratio, rscale_l, light_r_ratio = 4.5, 0.000136345, 0.2, 0.054054
_dwarf_mass = mass_l / light_mass_ratio
RS = rscale_l / light_r_ratio * (1 - light_r_ratio)
M200 = _dwarf_mass * (1 - light_mass_ratio)
PCRIT = 0.000679087369829744220469326744094105320596648627735869652
R200 = np.cbrt(M200 / (200 * PCRIT * 4 * np.pi / 3))
CONC = R200 / RS
RHO_S = 200 * CONC**3 * PCRIT / (3 * (np.log(1 + CONC) - CONC / (1 + CONC)))
RCUT = 10.0
RDECAY = 0.3 * RCUT
RHO_CUT = RHO_S / ((RCUT / RS) * (1 + RCUT / RS) ** 2)
DELTA = RCUT / RDECAY - (1 + 3 * RCUT / RS) / (1 + RCUT / RS)


def rho_model(rr):
    rr = np.asarray(rr, float)
    return np.where(rr > RCUT, RHO_CUT * (rr / RCUT) ** DELTA * np.exp(-(rr - RCUT) / RDECAY),
                    RHO_S / ((rr / RS) * (1 + rr / RS) ** 2))


# isotropic Jeans dispersion of the generating profile, and the model rate kappa rho 4 sigma / sqrt(pi)
LR = np.linspace(np.log(1e-6), np.log(400.0), 100001)
RG = np.exp(LR)
_mdm = integrate.cumulative_trapezoid(4 * np.pi * RG**3 * rho_model(RG), LR, initial=0.0)
_mtot = _mdm + mass_l * RG**3 / (RG**2 + rscale_l**2) ** 1.5
_F = rho_model(RG) * _mtot / RG**2 * RG
_I = np.zeros_like(RG)
_I[:-1] = np.cumsum((0.5 * (LR[1] - LR[0]) * (_F[:-1] + _F[1:]))[::-1])[::-1]
GAMMA_MODEL = KAPPA1 * rho_model(RG) * 4 * np.sqrt(_I / rho_model(RG)) / np.sqrt(np.pi)   # 1/Gyr at 1 cm^2/g
_W = 4 * np.pi * RG**3 * rho_model(RG)                     # mass per d ln r


def model_bin(a, b, h, mpart):
    m = (RG >= a) & (RG < b)
    gam = np.trapezoid((_W * GAMMA_MODEL)[m], LR[m]) / np.trapezoid(_W[m], LR[m])
    nh = np.trapezoid((_W * rho_model(RG) / mpart * 4 / 3 * np.pi * h**3)[m], LR[m]) / np.trapezoid(_W[m], LR[m])
    return gam, nh


def load_bodies(path):
    """Body lines of a milkyway_nbody output: ignore id x y z vx vy vz mass [scattered P nNeighbors dE]."""
    rows = []
    with open(need(path)) as f:
        for line in f:
            parts = line.split(",")
            if len(parts) >= 9 and parts[0].strip().lstrip("-").isdigit():
                vals = [float(p) for p in parts[:13]]
                rows.append(vals + [0.0] * (13 - len(vals)))
    return np.array(rows)


def analyse_rate_run(name, h):
    d = load_bodies(os.path.join(ARGS.rate_runs, name, "out.out"))
    pos, mass = d[:, 2:5], d[:, 8]
    prob, nn = d[:, 10], d[:, 11]
    rr = np.linalg.norm(pos - np.average(pos, axis=0, weights=mass), axis=1)
    turn = prob >= 0                     # -1 marks a partner hit before its own turn
    edges = np.geomspace(0.05, 6.0, 15)
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        sel = turn & (rr >= a) & (rr < b)
        if sel.sum() < 8:
            continue
        g = 2 * prob[sel] / DT_RATE
        gm, nm = model_bin(a, b, h, mass.mean())
        out.append((np.sqrt(a * b), g.mean(), g.std() / np.sqrt(sel.sum()), gm, nn[sel].mean(), nm, sel.sum()))
    return np.array(out), 2 * prob[turn].sum()


def fig_dwarf_rate():
    """Scatter rate per particle in the 50,000-body dwarf against the Jeans model."""
    runs = [("full_h1_k16", 1.0, 16, Q3), ("full_h1_k32", 1.0, 32, Q2), ("full_h1_k64", 1.0, 64, Q1),
            ("full_h01_k32", 0.1, 32, S2)]
    results = {name: analyse_rate_run(name, h) for name, h, k, col in runs}
    fig, (a, b) = new(1, 2, h=3.1)
    rm = np.geomspace(0.05, 6, 300)
    a.plot(rm, np.interp(np.log(rm), LR, GAMMA_MODEL), color=INK, lw=1.3,
           label=r"$\kappa\rho\,4\sigma/\sqrt{\pi}$ (Jeans model)")
    for name, h, k, col in runs:
        d, two_sum_p = results[name]
        lab = f"k = {k}, h = {h:g} kpc"
        a.errorbar(d[:, 0] * (1.0 + 0.03 * (k / 32 - 1) + (0.04 if h < 0.5 else 0)), d[:, 1], yerr=d[:, 2],
                   fmt="o", ms=3.8, color=col, mec=PAPER, mew=0.8, elinewidth=1.1, label=lab)
        b.plot(d[:, 0], d[:, 1] / d[:, 3], "o-", ms=3.8, lw=1.0, color=col, mec=PAPER, mew=0.8, label=lab)
        print(f"    {name}: 2 sum P per step = {two_sum_p:.3f}")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("distance from the dwarf center (kpc)")
    a.set_ylabel(r"scatter rate per particle, $2P_i/\Delta t$ (1/Gyr)")
    a.set_title(r"a  Sample dwarf, $\sigma/m = 1$ cm$^2$/g")
    a.legend(loc="lower left", fontsize=7.6)
    style(a, "both")
    b.axhspan(0.95, 1.05, color=GRID, alpha=0.5, lw=0)
    b.axhline(1, color=INK2, lw=0.8)
    b.set_xscale("log")
    b.set_ylim(0.3, 1.3)
    b.set_xlabel("distance from the dwarf center (kpc)")
    b.set_ylabel("code / model")
    b.set_title("b  Code / model")
    style(b)
    save(fig, "dwarf_rate")


def fig_dwarf_neighbors():
    """Neighbors found per turn against the count the density predicts."""
    runs = [("full_h01_k32", 0.1, 32, S2), ("full_h1_k64", 1.0, 64, Q1), ("full_h1_k32", 1.0, 32, Q2),
            ("full_h1_k16", 1.0, 16, Q3)]
    fig, a = new(1, 1, w=5.6, h=3.0)
    for name, h, k, col in runs:
        d, _ = analyse_rate_run(name, h)
        a.plot(d[:, 0], d[:, 4], "o", ms=4, color=col, mec=PAPER, mew=0.8, label=f"k = {k}, h = {h:g} kpc")
        a.plot(d[:, 0], np.minimum(d[:, 5], k), color=col, lw=1.1, alpha=0.9)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_ylim(0.05, 100)
    a.set_xlabel("distance from the dwarf center (kpc)")
    a.set_ylabel("neighbors found (mean)")
    a.set_title(r"Neighbor lists: points = code, lines = min($k$, $\frac{4}{3}\pi h^3\rho/m$)")
    a.legend(loc="lower left", fontsize=7.6)
    style(a, "both")
    save(fig, "dwarf_neighbors")


def shrink_center(pos, mass, shrink=0.85, nmin=1000):
    c = np.average(pos, axis=0, weights=mass)
    R = np.linalg.norm(pos - c, axis=1).max()
    while True:
        m = np.linalg.norm(pos - c, axis=1) < R
        if m.sum() < nmin:
            return c
        c = np.average(pos[m], axis=0, weights=mass[m])
        R *= shrink


def fig_core_formation():
    """Density and dispersion profiles of the isolated dwarf: initial, CDM and SIDM after 1 Gyr."""
    runs = [("initial (0.001 Gyr)", ARGS.initial or os.path.join(ARGS.rate_runs, "full_h1_k32", "out.out"), INK2),
            ("CDM, 1 Gyr", os.path.join(ARGS.long_runs, "iso_cdm", "out.out"), S2),
            ("SIDM 50 cm²/g, 1 Gyr", os.path.join(ARGS.long_runs, "iso_sidm", "out.out"), S1)]
    bodies = [(lab, load_bodies(path), col) for lab, path, col in runs]
    edges = np.geomspace(0.1, 10, 14)
    mid = np.sqrt(edges[1:] * edges[:-1])
    fig, (a, b) = new(1, 2, h=3.2)
    rr = np.geomspace(0.05, 12, 300)
    a.plot(rr, rho_model(rr), color=INK, lw=0.9, ls=":", label="generating NFW profile")
    for lab, d, col in bodies:
        pos, vel, mass = d[:, 2:5], d[:, 5:8], d[:, 8]
        c = shrink_center(pos, mass)
        r = np.linalg.norm(pos - c, axis=1)
        vc = np.average(vel[r < 1.0], axis=0, weights=mass[r < 1.0])
        rho, err, sig = [], [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (r >= lo) & (r < hi)
            vol = 4 / 3 * np.pi * (hi**3 - lo**3)
            rho.append(mass[m].sum() / vol)
            err.append(np.sqrt(m.sum()) * mass.mean() / vol)
            sig.append(np.sqrt(np.mean(np.sum((vel[m] - vc) ** 2, axis=1)) / 3) if m.sum() > 5 else np.nan)
        rho, err, sig = np.array(rho), np.array(err), np.array(sig) * KMS
        ok = rho > 0
        a.errorbar(mid[ok], rho[ok], yerr=err[ok], fmt="o-", ms=3.6, lw=1.1, color=col, mec=PAPER, mew=0.8,
                   elinewidth=0.9, label=lab)
        b.plot(mid, sig, "o-", ms=3.6, lw=1.1, color=col, mec=PAPER, mew=0.8, label=lab)
        print(f"    {lab}: rho(<0.5 kpc bins) = {np.round(rho[:5], 0)}, sigma = {np.round(sig[:8], 1)} km/s")
    g50 = 50.0 * np.exp(np.interp(np.log(rr), LR, np.log(np.maximum(GAMMA_MODEL, 1e-300))))
    r1 = float(np.exp(np.interp(0.0, -np.log(g50), np.log(rr))))     # Gamma(r1) * 1 Gyr = 1
    for ax in (a, b):
        ax.axvline(r1, color=S3, lw=1.2, ls=(0, (4, 2)))
    a.text(r1 * 1.08, 3e3, rf"$r_1$ = {r1:.2f} kpc" + "\n" + r"($\Gamma t = 1$)", color=INK, fontsize=8)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlim(0.09, 11)
    a.set_ylim(0.3, 3e4)
    a.set_xlabel("distance from the dwarf center (kpc)")
    a.set_ylabel(r"dark-matter density (SMU kpc$^{-3}$)")
    a.set_title("a  Density: the cusp becomes a core")
    a.legend(loc="lower left", fontsize=7.6)
    style(a, "both")
    b.set_xscale("log")
    b.set_xlim(0.09, 11)
    b.set_ylim(0, 52)
    b.set_xlabel("distance from the dwarf center (kpc)")
    b.set_ylabel("1D velocity dispersion (km/s)")
    b.set_title("b  Dispersion: the center heats")
    b.legend(loc="lower right", fontsize=7.6)
    style(b)
    save(fig, "core_formation")
    print(f"    r1 = {r1:.2f} kpc at 50 cm^2/g and 1 Gyr")


def dense_center(pos, k=32, top=50):
    """Mean position of the 50 particles with the highest 32-nearest-neighbor density."""
    dist, _ = spatial.cKDTree(pos).query(pos, k=k + 1)
    dens = k / (4 / 3 * np.pi * dist[:, k] ** 3)
    return pos[np.argsort(dens)[-top:]].mean(0), float(dens.max())


def bound_fraction(d):
    """Share of particles bound to the remnant: spherical potential of the bound particles, iterated."""
    pos, vel, mass = d[:, 2:5], d[:, 5:8], d[:, 8]
    c = shrink_center(pos, mass)
    r = np.linalg.norm(pos - c, axis=1)
    vc = np.average(vel[r < 1.0], axis=0, weights=mass[r < 1.0])
    order = np.argsort(r)
    rs, ms = np.maximum(r[order], 1e-4), mass[order]
    b = np.ones(len(r), bool)
    for _ in range(5):
        mb = np.where(b, ms, 0.0)
        phi = -np.cumsum(mb) / rs - (np.cumsum((mb / rs)[::-1])[::-1] - mb / rs)
        b = 0.5 * np.sum((vel[order] - vc) ** 2, axis=1) + phi < 0
    return b.mean()


def fig_orbit_runs():
    """The dwarf after 1 Gyr on its orbit: CDM, SIDM halo channel only, SIDM both channels."""
    names = [("mw_cdm", "CDM", S2), ("mw_halo", "SIDM, halo channel only", S3), ("mw_sidm", "SIDM, both channels", S1)]
    names = [(k, lab, col, load_bodies(os.path.join(ARGS.long_runs, k, "out.out"))) for k, lab, col in names
             if os.path.exists(os.path.join(ARGS.long_runs, k, "out.out"))]
    if not names:
        raise Missing(os.path.join(ARGS.long_runs, "mw_*/out.out"))
    fig = plt.figure(figsize=(7.2, 5.6), layout="constrained")
    gs = fig.add_gridspec(2, len(names), height_ratios=[1, 1.05])
    cmap = LinearSegmentedColormap.from_list("ink", [(0.42, 0.62, 0.88, 0.0), (0.16, 0.47, 0.84, 0.55),
                                                     (0.06, 0.26, 0.55, 1.0)])
    ext = [-60, 60, -60, 60]
    for i, (key, lab, col, d) in enumerate(names):
        ax = fig.add_subplot(gs[0, i])
        H, _, _ = np.histogram2d(d[:, 2], d[:, 4], bins=200, range=[ext[:2], ext[2:]])
        with np.errstate(divide="ignore"):
            Hm = np.ma.masked_where(H == 0, np.log10(H))
        ax.imshow(Hm.T, origin="lower", extent=ext, cmap=cmap, vmin=0, vmax=3.2, interpolation="nearest")
        ax.plot([0], [0], "+", color=INK, ms=7, mew=1.2)
        ax.set_xlim(ext[:2])
        ax.set_ylim(ext[2:])
        ax.set_aspect("equal")
        ax.set_xlabel("x (kpc)")
        if i == 0:
            ax.set_ylabel("z (kpc)")
        else:
            ax.set_yticklabels([])
        ax.set_title("abc"[i] + "  " + lab, fontsize=8.6)
        style(ax, None)
    split = max(1, len(names) // 2 + len(names) % 2)
    a = fig.add_subplot(gs[1, :split])
    b = fig.add_subplot(gs[1, split:]) if split < len(names) else None
    edges = np.geomspace(0.2, 30, 16)
    mid = np.sqrt(edges[1:] * edges[:-1])
    dd = np.geomspace(0.2, 60, 120)
    for key, lab, col, d in names:
        pos, mass = d[:, 2:5], d[:, 8]
        c, dmax = dense_center(pos)
        r = np.linalg.norm(pos - c, axis=1)
        rho = np.array([mass[(r >= lo) & (r < hi)].sum() / (4 / 3 * np.pi * (hi**3 - lo**3))
                        for lo, hi in zip(edges[:-1], edges[1:])])
        ok = rho > 0
        a.plot(mid[ok], rho[ok], "o-", ms=3.6, lw=1.1, color=col, mec=PAPER, mew=0.8, label=lab)
        if b is not None:
            b.plot(dd, [(r < x).mean() for x in dd], color=col, lw=1.6, label=lab)
        print(f"    {key}: densest point {dmax:.1f} SMU/kpc^3, within 5 kpc {100 * (r < 5).mean():.2f}%, "
              f"bound {100 * bound_fraction(d):.1f}%")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlabel("distance from the densest point (kpc)")
    a.set_ylabel(r"density (SMU kpc$^{-3}$)")
    a.set_title("d  Around the remnant")
    a.legend(loc="lower left", fontsize=7.4)
    style(a, "both")
    if b is not None:
        b.set_xscale("log")
        b.set_ylim(0, 1.02)
        b.set_xlabel("distance d (kpc)")
        b.set_ylabel("fraction of dark matter within d")
        b.set_title("e  Still together")
        style(b)
    save(fig, "orbit_runs")


FIGURES = [fig_density_estimator, fig_probability, fig_pair_isotropy, fig_halo_draws, fig_halo_partners,
           fig_thermalization, fig_halo_energy, fig_halo_rate, fig_beta_laws, fig_jeans_profiles, fig_jeans_map,
           fig_jeans_accuracy, fig_dwarf_rate, fig_dwarf_neighbors, fig_core_formation, fig_orbit_runs]


def main():
    global ARGS
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--data", default="data", help="directory written by sidm_figure_data (default: data)")
    p.add_argument("--rate-runs", default="runs", help="directory with full_h1_k16, ... (default: runs)")
    p.add_argument("--long-runs", default="runs", help="directory with iso_cdm, iso_sidm, mw_cdm, mw_halo, mw_sidm")
    p.add_argument("--initial", default=None, help="initial-state out.out (default: RATE/full_h1_k32/out.out)")
    p.add_argument("--out", default="figures", help="output directory (default: figures)")
    p.add_argument("--formats", default="png,pdf", help="comma-separated: png, pdf, svg (default: png,pdf)")
    p.add_argument("--dpi", type=int, default=200)
    p.add_argument("--only", default="", help="comma-separated figure names, e.g. core_formation,halo_rate")
    p.add_argument("--list", action="store_true", help="list the figure names and exit")
    ARGS = p.parse_args()
    ARGS.formats = [f.strip() for f in ARGS.formats.split(",") if f.strip()]
    names = {f.__name__[4:]: f for f in FIGURES}
    if ARGS.list:
        print("\n".join(names))
        return 0
    chosen = [n.strip() for n in ARGS.only.split(",") if n.strip()] or list(names)
    unknown = [n for n in chosen if n not in names]
    if unknown:
        p.error(f"unknown figure(s): {', '.join(unknown)}; use --list")
    skipped = []
    for n in chosen:
        print(n)
        try:
            names[n]()
        except Missing as e:
            print(f"  skipped: missing {e}")
            skipped.append(n)
    print(f"\n{len(chosen) - len(skipped)} of {len(chosen)} figures written to {os.path.abspath(ARGS.out)}"
          + (f"; skipped {', '.join(skipped)}" if skipped else ""))
    return 1 if skipped else 0


if __name__ == "__main__":
    sys.exit(main())
