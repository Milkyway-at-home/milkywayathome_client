#!/usr/bin/env python3
"""Size the SIDM Jeans grid offline: how many radii (rows) and polar angles
(rays) the grid needs so that its error in sigma_r stays below a tolerance.

The N-body code reads the grid size from the Lua context (sidmJeansRmax,
sidmJeansRows, sidmJeansRays) and does no sizing of its own. This script
computes those three numbers for a given potential, anisotropy law and table
edge, checks them, and prints the Lua lines to use. Rerun it whenever the
potential, the anisotropy law or the edge changes. It never runs as part of a
simulation.

    python3 sidm_figures/jeans_grid_size.py                 # sample Milky Way, all laws
    python3 sidm_figures/jeans_grid_size.py --law zero --edge 400

Inputs (defaults are the sample workunit, nbody/sample_workunits/for_developers.lua):
    --halo nfwmass|nfw, --halo-mass or --vhalo, --halo-scale   Halo.nfwmass / Halo.nfw
    --bulge-mass, --bulge-scale                                Spherical.hernquist
    --disk-mass, --disk-a, --disk-b                            Disk.miyamotoNagai
    --law all|ludlow|hansen-stadel|zero   (all: size for the worst of the three)
    --edge (kpc), --rmin (kpc, the code's SIDM_JEANS_RMIN), --tol, --safety

What it computes
    The grid solves, along each ray at polar angle theta, the radial Jeans
    equation  sigma_r^2(r) = (1/rho) * integral_r^inf e^(lambda(r')-lambda(r)) rho g dr',
    lambda = integral 2 beta d ln r, with the trapezoid in l = ln r, and looks
    sigma_r up by linear interpolation in ln r and theta. Three errors:

    1. Rows (radial step Delta). The composite trapezoid errs by
           T - integral = (h^2 / 12) [f'(b) - f'(a)] + O(h^4)     (Euler-Maclaurin)
       The code sums y = r e^lambda rho g in l from l = ln r outward and y' = 0
       far out, so the integral is off by -(Delta^2/12) y'(l) and sigma, which
       goes as its square root, by
           delta sigma / sigma = (Delta^2 / 24) K,   K = -y'/I.
       K grows outward and depends on the anisotropy law and the potential. With
       K_max over rmin..edge and all rays,
           Delta = safety * sqrt(24 tol / K_max),   rows = ceil(ln(edge/rmin)/Delta) + 1.
    2. Interpolating between rows: at most (Delta^2/8) |sigma''|/sigma, about
       1/20 of item 1; it is covered by the safety factor.
    3. Rays (angle step). Linear interpolation across a gap h errs by at most
       (h^2/8) max|d2 sigma/d theta2| / sigma. The bend is sharpest just above
       the disk plane (a disk of thickness b spans b/r radians), so the script
       measures the actual interpolation error for gaps of 3, 2, 1.5, 1, 0.5,
       0.25 and 0.125 deg against exact values on a fine latitude grid and keeps
       the largest gap within tol for every law. rays = 90/gap + 1.

    Then it validates: a line-for-line copy of nbSidmJeansBuildSized and
    nbSidmJeansLookup at the chosen size (including the sum past the edge,
    which stops at the first slice that adds nothing to the running sum in
    double precision) is compared with the exact values. The worst error must
    be within tol.

Units: kpc, Gyr, structure mass units, G = 1; 1 kpc/Gyr = 0.977792 km/s.
Runtime: a few minutes for all three laws (numpy only).
"""
import argparse
import math
import sys
import time

import numpy as np

KMS = 0.977792
LAWS = ("ludlow", "hansen-stadel", "zero")
GAPS_DEG = (3.0, 2.0, 1.5, 1.0, 0.5, 0.25, 0.125)
RCAP = 1.0e20           # SIDM_JEANS_RCAP
R_EXACT = 1.0e10        # outer end of the exact reference integral
N_EXACT = 40001         # Simpson points for the exact reference
_erf = np.vectorize(math.erf, otypes=[float])


class Model:
    """The potential and halo of the sample workunit, as in nbody_potential.c."""

    def __init__(self, a):
        self.rs = a.halo_scale
        if a.halo == "nfwmass":
            self.Mh = a.halo_mass
        else:
            if a.vhalo is None:
                sys.exit("--halo nfw needs --vhalo")
            self.Mh = a.vhalo ** 2 * a.halo_scale / 0.2162165954      # as in nfwHaloAccel
        self.Mb, self.ab = a.bulge_mass, a.bulge_scale
        self.Md, self.ad, self.bd = a.disk_mass, a.disk_a, a.disk_b

    def gamma(self, r):
        return -1.0 - 2.0 * r / (self.rs + r)

    def beta(self, law, r):
        g = self.gamma(r)
        if law == "ludlow":                       # nbSidmBeta
            return 0.5 * 0.313 * (1.0 + _erf(np.log((0.656 * g) ** 2)))
        if law == "hansen-stadel":
            return -0.2 * (g + 0.8)
        return 0.0 * g

    def rho(self, r):
        """Halo density shape; its normalization cancels in sigma_r."""
        x = r / self.rs
        return 1.0 / (x * (1.0 + x) ** 2)

    def g(self, r, th):
        """Inward acceleration -a.x/r along the ray at polar angle th (from z)."""
        s, c = np.sin(th), np.cos(th)
        R, z = r * s, r * c
        gh = self.Mh / r ** 2 * (np.log1p(r / self.rs) - r / (self.rs + r))
        gb = self.Mb / (r + self.ab) ** 2
        zp = np.sqrt(z * z + self.bd * self.bd)
        den = (R * R + (self.ad + zp) ** 2) ** 1.5
        return gh + gb + (self.Md * R / den) * s + (self.Md * z * (self.ad + zp) / (zp * den)) * c


def exact_sigma(m, law, r, thetas):
    """Exact per-ray sigma_r at radius r for each polar angle (Simpson in ln r)."""
    l = np.linspace(np.log(r), np.log(R_EXACT), N_EXACT)
    rr = np.exp(l)
    h = l[1] - l[0]
    b = m.beta(law, rr)
    dlam = np.concatenate([[0.0], np.cumsum((b[:-1] + b[1:]) * h)])
    w = np.ones(N_EXACT)
    w[1:-1:2] = 4.0
    w[2:-1:2] = 2.0
    base = rr * np.exp(dlam) * m.rho(rr) * w * (h / 3.0)
    return np.array([math.sqrt(np.dot(base, m.g(rr, t)) / m.rho(r)) for t in np.atleast_1d(thetas)])


def k_max(m, law, rmin, edge):
    """Largest K = -y'/I over rmin..edge on rays from the pole to the plane."""
    l = np.arange(np.log(rmin), np.log(R_EXACT), 2.0e-4)
    rr = np.exp(l)
    h = l[1] - l[0]
    b = m.beta(law, rr)
    lam = np.concatenate([[0.0], np.cumsum((b[:-1] + b[1:]) * h)])
    inside = rr <= edge * (1.0 + 1e-12)
    out = {}
    for deg in (0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 85.0, 89.0, 90.0):
        y = rr * np.exp(lam) * m.rho(rr) * m.g(rr, math.radians(deg))
        I = np.concatenate([np.cumsum((0.5 * (y[1:] + y[:-1]) * h)[::-1])[::-1], [0.0]])
        K = -np.gradient(y, h) / np.where(I > 0, I, np.nan)
        out[deg] = (rr[inside], K[inside])
    kmax = max(np.nanmax(K) for _, K in out.values())
    return kmax, out


def build_grid(m, law, nR, nT, rmin, edge):
    """Line-for-line copy of nbSidmJeansBuildSized (adaptive stop past the edge)."""
    D = math.log(edge / rmin) / (nR - 1)
    nAll = max(int(math.ceil(math.log(RCAP / rmin) / D)) + 1, nR + 2)
    r = rmin * np.exp(np.arange(nAll) * D)
    b = m.beta(law, r)
    lam = np.concatenate([[0.0], np.cumsum((b[:-1] + b[1:]) * D)])
    rho = m.rho(r)
    dT = 0.5 * math.pi / (nT - 1)
    sig = np.zeros((nR, nT))
    stops = []
    for k in range(nT):
        th = 0.5 * math.pi if k == nT - 1 else k * dT
        F = np.exp(lam) * rho * m.g(r, th)
        sl = 0.5 * D * (r[:-1] * F[:-1] + r[1:] * F[1:])      # slice j: r_j to r_{j+1}
        out = sl[nR - 1:]
        S = np.concatenate([[0.0], np.cumsum(out)[:-1]])       # running sum before slice j, in order
        hit = np.nonzero((out >= 0.0) & ~(S + out > S))[0]     # first slice that adds nothing
        if len(hit) == 0:
            sys.exit(f"the sum past {edge} kpc does not converge by {RCAP:g} kpc ({law}, theta {math.degrees(th):g})")
        last = nR - 1 + hit[0]
        I = np.concatenate([np.cumsum(sl[:last][::-1])[::-1], [0.0]])
        sig[:, k] = np.sqrt(I[:nR] * np.exp(-lam[:nR]) / rho[:nR])
        stops.append((last + 1, r[last]))
    return dict(sig=sig, D=D, lnR=math.log(rmin), nR=nR, nT=nT, dT=dT, stops=stops)


def lookup(G, r, th):
    """Copy of nbSidmJeansLookup (sigma_r only)."""
    def cell(s, n):
        if not s > 0:
            return 0, 0.0
        if s >= n - 1:
            return n - 2, 1.0
        i = int(s)
        return i, s - i
    i, a = cell((math.log(r) - G["lnR"]) / G["D"], G["nR"])
    k, b = cell(th / G["dT"], G["nT"])
    S = G["sig"]
    return ((1 - a) * (1 - b) * S[i, k] + a * (1 - b) * S[i + 1, k]
            + (1 - a) * b * S[i, k + 1] + a * b * S[i + 1, k + 1])


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--halo", choices=("nfwmass", "nfw"), default="nfwmass")
    p.add_argument("--halo-mass", type=float, default=1.96591393e6)
    p.add_argument("--vhalo", type=float, default=None)
    p.add_argument("--halo-scale", type=float, default=16.0)
    p.add_argument("--bulge-mass", type=float, default=20243.965)
    p.add_argument("--bulge-scale", type=float, default=0.442)
    p.add_argument("--disk-mass", type=float, default=305908.804)
    p.add_argument("--disk-a", type=float, default=3.0)
    p.add_argument("--disk-b", type=float, default=0.28)
    p.add_argument("--law", choices=("all",) + LAWS, default="all")
    p.add_argument("--edge", type=float, default=150.0)
    p.add_argument("--rmin", type=float, default=0.1)
    p.add_argument("--tol", type=float, default=1.0e-4)
    p.add_argument("--safety", type=float, default=0.95)
    a = p.parse_args()
    if not a.edge > a.rmin:
        sys.exit("--edge must be greater than --rmin")

    t0 = time.time()
    m = Model(a)
    laws = LAWS if a.law == "all" else (a.law,)
    tol = a.tol
    print(f"Jeans grid size for tolerance {tol:g}, edge {a.edge:g} kpc, laws: {', '.join(laws)}\n")

    # 1. Rows from the trapezoid error formula.
    print("1. Rows. Trapezoid error at a row: delta sigma/sigma = (Delta^2/24) K, K = -y'/I")
    print("   K on the pole (0 deg) and the plane (90 deg):")
    rows = {}
    for law in laws:
        kmax, per = k_max(m, law, a.rmin, a.edge)
        D = a.safety * math.sqrt(24.0 * tol / kmax)
        n = int(math.ceil(math.log(a.edge / a.rmin) / D)) + 1
        rows[law] = n
        cols = [x for x in (15.0, 50.0, 150.0, a.edge) if x <= a.edge]
        cols = sorted(set(cols))
        def kat(deg, x):
            rr, K = per[deg]
            return np.interp(math.log(x), np.log(rr), K)
        print(f"   {law:13s} " + "  ".join(f"{x:g} kpc: {kat(0.0, x):5.2f} / {kat(90.0, x):5.2f}" for x in cols)
              + f"   K_max {kmax:.2f} -> Delta {D:.5f} -> {n} rows")
    nR = max(rows.values())
    D = math.log(a.edge / a.rmin) / (nR - 1)
    print(f"   rows = {nR} (step {D:.5f} in ln r), set by {max(rows, key=rows.get)}\n")

    # 2. Rays from the measured angle-interpolation error.
    # Radii from 0.5 kpc (the bulge-dominated center is never visited) to the edge.
    r_lo = max(a.rmin, 0.5)
    radii = sorted(set(np.round(np.exp(np.linspace(math.log(r_lo), math.log(a.edge), 25)), 6))
                   | ({15.0} if 15.0 <= a.edge else set()))
    print("2. Rays. Worst error of linear interpolation between exact ray values,")
    print(f"   over {len(radii)} radii from {r_lo:g} kpc to the edge and latitudes every 0.05 deg below 6 deg, 0.5 deg above")
    lat_fine = np.concatenate([np.arange(0.0, 6.0, 0.05), np.arange(6.0, 90.0001, 0.5)])
    th_fine = np.radians(90.0 - lat_fine)[::-1]                    # increasing theta
    th_rays = np.radians(np.arange(0.0, 90.0001, min(GAPS_DEG)))   # every gap's rays are a subset
    exact_fine, exact_rays = {}, {}
    for law in laws:
        for r in radii:
            exact_fine[law, r] = exact_sigma(m, law, r, th_fine)
            exact_rays[law, r] = exact_sigma(m, law, r, th_rays)
    chosen = None
    print("   gap      " + "  ".join(f"{law:>13s}" for law in laws) + "   bound (gap^2/8)|s''|/s")
    for gap in GAPS_DEG:
        stride = int(round(gap / min(GAPS_DEG)))
        worst = {}
        bound = 0.0
        for law in laws:
            w = 0.0
            for r in radii:
                ev = exact_rays[law, r][::stride]
                rays = th_rays[::stride]
                w = max(w, np.max(np.abs(np.interp(th_fine, rays, ev) / exact_fine[law, r] - 1.0)))
                s = exact_rays[law, r]
                hh = math.radians(min(GAPS_DEG))
                ext = np.concatenate([[s[1]], s, [s[-2]]])         # mirror at the pole and the plane
                curv = np.max(np.abs(ext[2:] - 2 * ext[1:-1] + ext[:-2]) / (hh * hh * s))
                bound = max(bound, math.radians(gap) ** 2 / 8.0 * curv)
            worst[law] = w
        ok = all(v <= tol for v in worst.values())
        if ok and chosen is None:
            chosen = gap
        print(f"   {gap:5.3g} deg " + "  ".join(f"{100 * worst[law]:12.4f}%" for law in laws)
              + f"   {100 * bound:.4f}%" + ("   <- largest gap within tol" if ok and chosen == gap else ""))
    if chosen is None:
        sys.exit(f"no gap down to {min(GAPS_DEG)} deg meets tol {tol:g}")
    nT = int(round(90.0 / chosen)) + 1
    print(f"   rays = {nT} ({chosen:g} deg apart)\n")

    # 3. Validation with a copy of the C build and lookup.
    print(f"3. Validation: copy of nbSidmJeansBuildSized/nbSidmJeansLookup at {nR} rows x {nT} rays")
    worst_all = 0.0
    for law in laws:
        G = build_grid(m, law, nR, nT, a.rmin, a.edge)
        per_r = []
        for r in radii:
            e = np.array([lookup(G, r, t) for t in th_fine]) / exact_fine[law, r] - 1.0
            i = int(np.argmax(np.abs(e)))
            per_r.append((r, e[i], 90.0 - math.degrees(th_fine[i])))
        wr = max(per_r, key=lambda x: abs(x[1]))
        worst_all = max(worst_all, abs(wr[1]))
        pts = sorted(set(s[0] for s in G["stops"]))
        rstop = max(s[1] for s in G["stops"])
        print(f"   {law:13s} worst {100 * wr[1]:+.5f}% at r = {wr[0]:.3g} kpc, b = {wr[2]:.2f} deg; "
              f"sum past the edge stops after {pts[0]}-{pts[-1]} points per ray, out to {rstop:.3g} kpc")
        print("      by radius: " + ", ".join(f"{r:.3g}: {100 * e:+.4f}%" for r, e, _ in per_r[::3]))
    status = "within" if worst_all <= tol else "OVER"
    print(f"   worst over all laws {100 * worst_all:.5f}% ({status} tol {100 * tol:g}%)\n")

    # 4. Summary.
    print("4. Lua settings (for_developers.lua; defaults in nbody/src/nbody_defaults.c):")
    print(f"   SIDM_jeans_rmax = {a.edge:g}")
    print(f"   SIDM_jeans_rows = {nR}")
    print(f"   SIDM_jeans_rays = {nT}")
    print(f"   table {nR} x {nT} x 8 B = {nR * nT * 8 / 1024:.0f} KB")
    print(f"   command: python3 {' '.join(sys.argv)}")
    print(f"   ({time.time() - t0:.0f} s)")
    return 0 if worst_all <= tol else 1


if __name__ == "__main__":
    sys.exit(main())
