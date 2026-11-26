/* Copyright (c) 2026 Rensselaer Polytechnic Institute.

This file is part of Milkway@Home.

Milkyway@Home is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

Milkyway@Home is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with Milkyway@Home.  If not, see <http://www.gnu.org/licenses/>.
*/

/* Halo velocity widths for the SIDM halo channel from the radial Jeans
 * equation.
 *
 * For a steady, non-rotating, spherical halo population with density rho(r)
 * and anisotropy beta(r), in a field with inward acceleration g,
 *
 *     d(rho sigma_r^2)/dr + (2 beta / r) rho sigma_r^2 = -rho g
 *
 * With lambda = integral of 2 beta d ln r as integrating factor,
 *
 *     sigma_r^2(r) = e^{-lambda(r)} / rho(r) * integral_r^inf F dr',
 *     F = e^lambda rho g
 *
 * rho and beta depend only on r, but the disk makes g depend on height, so
 * each polar angle theta gets its own radial solve with the acceleration
 * along that ray. theta is measured from the Galactic z-axis: theta = 0 points
 * up, theta = 90 deg lies in the disk plane (latitude b = 90 deg - theta).
 * Only the half-plane y = 0, z >= 0 is sampled, which is exact for an
 * axisymmetric potential that is mirror-symmetric about the disk.
 *
 * Grid size. The table has sidmJeansRows radii evenly spaced in ln r from
 * SIDM_JEANS_RMIN to sidmJeansRmax and sidmJeansRays angles evenly spaced from
 * theta = 0 to 90 deg, all from the Lua context. The defaults are sized offline
 * by sidm_figures/jeans_grid_size.py to keep the grid's error in sigma_r below
 * 1e-4 for the sample Milky Way with any of the three beta laws:
 *   - the trapezoid in l = ln r errs at a row by (Delta^2 / 24) K, with
 *     K = -y'/I and y = r F (the leading Euler-Maclaurin term, halved because
 *     sigma goes as the square root of the integral);
 *   - linear interpolation between angles errs by at most
 *     (dTheta^2 / 8) |d2 sigma / d theta2| / sigma, largest just above the
 *     thin disk.
 * The code itself does no sizing.
 *
 * Past the edge. The integral is not cut at the last radius. The same log grid
 * continues outward along each ray, adding trapezoid slices to a running sum,
 * until a slice adds nothing to the sum in double precision. The slices keep
 * shrinking, so the ones left out change sigma_r by about 1e-15, far below the
 * grid's own error, and nothing is assumed about the integrand's shape. This
 * replaces the spec's power-law tail.
 *
 * Accepted limitations: radial Jeans only, with no sigma_r-theta cross term,
 * and each ray's own g with a spherical rho. The spread across angles
 * estimates the error: about 10% at 5 kpc and under 1% beyond 50 kpc.
 */

#include "nbody_priv.h"
#include "nbody_sidm_jeans.h"
#include "nbody_potential.h"
#include "nbody_density.h"

/* Velocity anisotropy beta(gamma), where gamma = dln(rho)/dln(r) of the halo.
 * For NFW, gamma = -1 - 2r/(r_s + r): -1 at the center, -3 far out.
 *
 *   "hansen-stadel": beta = -0.2 * (gamma + 0.8)
 *       Hansen & Stadel 2006, JCAP, astro-ph/0510656, Eq. 3.
 *       Fit to simulated halos; trusted for gamma > -3.
 *
 *   "ludlow" (default): beta = (beta_inf / 2) * [1 + erf(ln((A * gamma)^2))]
 *       Ludlow et al. 2011, arXiv:1102.0002, Eq. 5.
 *       beta_inf = 0.313, A = 0.656 are the middle Einasto-alpha bin
 *       (<alpha> = 0.178) of their Table 1, not a universal fit.
 *
 *   "zero": beta = 0 (isotropic orbits).
 *
 * All three give beta < 1 for -3 <= gamma <= -1, so sigma_t = sigma_r *
 * sqrt(1 - beta) is real.
 */
real nbSidmBeta(SidmBeta law, real gamma)
{
    switch (law)
    {
        case SidmBetaHansenStadel:
            return -0.2 * (gamma + 0.8);

        case SidmBetaLudlow:
        {
            const real betaInf = 0.313;
            const real A = 0.656;
            return 0.5 * betaInf * (1.0 + mw_erf(mw_log(sqr(A * gamma))));
        }

        case SidmBetaZero:
            return 0.0;

        case InvalidSidmBeta:
        default:
            mw_fail("Invalid sidmBeta %d\n", (int) law);
            return 0.0;
    }
}

void nbSidmJeansFree(NBodySidmJeansGrid* grid)
{
    if (!grid)
        return;
    mwFreeA(grid->sigmaR);
    mwFreeA(grid);
}

static NBodySidmJeansGrid* sidmJeansFail(NBodySidmJeansGrid* grid, real* r, real* rho,
                                         real* lambda, real* F, real* I)
{
    nbSidmJeansFree(grid);
    mwFreeA(r);
    mwFreeA(rho);
    mwFreeA(lambda);
    mwFreeA(F);
    mwFreeA(I);
    return NULL;
}

/* F = e^lambda rho g at radius r on the ray at angle theta, with the signed
 * inward acceleration, so a sign error stops the run instead of
 * hiding. */
static mwbool sidmJeansF(const Potential* pot, real time, real theta, real sinT, real cosT,
                         real r, real lambda, real rho, real* F)
{
    mwvector x, a;
    real g;

    SET_VECTOR(x, r * sinT, 0.0, r * cosT);
    a = nbExtAcceleration(pot, x, time);
    g = -mw_dotv(a, x) / r;
    if (!(g > 0.0))
    {
        mw_printf("SIDM Jeans grid: inward acceleration is %g at r = %g kpc, "
                  "theta = %g deg; it must be positive\n",
                  g, r, theta * 180.0 / M_PI);
        return FALSE;
    }
    *F = mw_exp(lambda) * rho * g;
    return TRUE;
}

NBodySidmJeansGrid* nbSidmJeansBuildSized(const Potential* pot, SidmBeta law, real time,
                                          int nR, int nTheta, real rMin, real rMax, real rStop,
                                          NBodyStatus* rc)
{
    const real rs = pot->halo.scaleLength;
    const real rEnd = (rStop > 0.0) ? rStop : SIDM_JEANS_RCAP;
    NBodySidmJeansGrid* grid;
    real *r, *rho, *lambda, *F, *I;
    real dlnR, betaPrev = 0.0;
    int nAll, i, k;

    *rc = NBODY_ERROR;
    if (nR < 3 || nTheta < 2 || !(rMin > 0.0) || !(rMax > rMin) || !(rEnd > rMax))
    {
        mw_printf("SIDM Jeans grid: bad size (%d radii, %d angles, %g to %g kpc, sum to %g kpc)\n",
                  nR, nTheta, rMin, rMax, rEnd);
        return NULL;
    }

    /* One log grid from rMin past the edge out to rEnd, shared by all rays.
     * The table's rows are its first nR points. */
    dlnR = mw_log(rMax / rMin) / (real) (nR - 1);
    nAll = (int) mw_ceil(mw_log(rEnd / rMin) / dlnR) + 1;
    if (nAll < nR + 2)
        nAll = nR + 2;

    grid = (NBodySidmJeansGrid*) mwCallocA(1, sizeof(NBodySidmJeansGrid));
    r = (real*) mwMallocA(nAll * sizeof(real));
    rho = (real*) mwMallocA(nAll * sizeof(real));
    lambda = (real*) mwMallocA(nAll * sizeof(real));
    F = (real*) mwMallocA(nAll * sizeof(real));
    I = (real*) mwMallocA(nAll * sizeof(real));
    if (!grid || !r || !rho || !lambda || !F || !I)
        return sidmJeansFail(grid, r, rho, lambda, F, I);

    grid->nR = nR;
    grid->nTheta = nTheta;
    grid->lnRmin = mw_log(rMin);
    grid->dlnR = dlnR;
    grid->dTheta = (0.5 * M_PI) / (real) (nTheta - 1);
    grid->sigmaR = (real*) mwMallocA((size_t) nR * nTheta * sizeof(real));
    grid->law = law;
    grid->rs = rs;
    grid->nSumMin = nAll;
    grid->nSumMax = 0;
    grid->rSumMax = 0.0;
    if (!grid->sigmaR)
        return sidmJeansFail(grid, r, rho, lambda, F, I);

    /* Radii, halo density, slope gamma, beta, and lambda by the trapezoid in
     * ln r. Only differences of lambda matter, so it starts at 0 on the first
     * radius. */
    for (i = 0; i < nAll; i++)
    {
        mwvector x;
        real beta;

        r[i] = rMin * mw_exp((real) i * dlnR);
        SET_VECTOR(x, r[i], 0.0, 0.0);
        rho[i] = nbHaloDensity(pot, x);
        if (!(rho[i] > 0.0))
        {
            mw_printf("SIDM Jeans grid: halo density is %g at r = %g kpc\n", rho[i], r[i]);
            return sidmJeansFail(grid, r, rho, lambda, F, I);
        }
        beta = nbSidmBeta(law, -1.0 - 2.0 * r[i] / (rs + r[i]));
        lambda[i] = (i == 0) ? 0.0 : lambda[i - 1] + (betaPrev + beta) * dlnR;
        betaPrev = beta;
    }

    for (k = 0; k < nTheta; k++)
    {
        const real theta = (k == nTheta - 1) ? 0.5 * M_PI : (real) k * grid->dTheta;
        const real sinT = mw_sin(theta);
        const real cosT = mw_cos(theta);
        int last = -1;

        for (i = 0; i < nR; i++)
        {
            if (!sidmJeansF(pot, time, theta, sinT, cosT, r[i], lambda[i], rho[i], &F[i]))
                return sidmJeansFail(grid, r, rho, lambda, F, I);
        }

        if (rStop > 0.0)
        {
            /* Reference: carry the sum out to rStop and drop the rest. */
            for (i = nR; i < nAll; i++)
            {
                if (!sidmJeansF(pot, time, theta, sinT, cosT, r[i], lambda[i], rho[i], &F[i]))
                    return sidmJeansFail(grid, r, rho, lambda, F, I);
            }
            last = nAll - 1;
        }
        else
        {
            /* March outward from the edge row; slice j runs from r_j to r_{j+1}.
             * Stop at the first slice that adds nothing to the running sum S in
             * double precision. The slices keep shrinking, so those left out
             * change sigma_r by a few units in the last place at most. A NaN
             * slice never stops the sum, so it runs to the cap and fails. */
            real S = 0.0;
            int j;

            for (j = nR - 1; j + 1 < nAll; j++)
            {
                real s;

                if (!sidmJeansF(pot, time, theta, sinT, cosT, r[j + 1], lambda[j + 1], rho[j + 1], &F[j + 1]))
                    return sidmJeansFail(grid, r, rho, lambda, F, I);
                s = 0.5 * dlnR * (r[j] * F[j] + r[j + 1] * F[j + 1]);
                if (s >= 0.0 && !(S + s > S))
                {
                    last = j;
                    break;
                }
                S += s;
            }
            if (last < 0)
            {
                mw_printf("SIDM Jeans grid: the integral beyond %g kpc has not converged by %g kpc "
                          "at theta = %g deg\n", rMax, rEnd, theta * 180.0 / M_PI);
                return sidmJeansFail(grid, r, rho, lambda, F, I);
            }
        }

        /* Walk inward with the trapezoid in l = ln r from where the rest of the
         * integral is below rounding. dr = r dl, so each slice is r Delta wide,
         * not Delta. */
        I[last] = 0.0;
        for (i = last - 1; i >= 0; i--)
            I[i] = I[i + 1] + 0.5 * dlnR * (r[i] * F[i] + r[i + 1] * F[i + 1]);

        for (i = 0; i < nR; i++)
            grid->sigmaR[i * nTheta + k] = mw_sqrt(I[i] * mw_exp(-lambda[i]) / rho[i]);

        if (last + 1 < grid->nSumMin)
            grid->nSumMin = last + 1;
        if (last + 1 > grid->nSumMax)
            grid->nSumMax = last + 1;
        grid->rSumMax = mw_fmax(grid->rSumMax, r[last]);
    }

    mwFreeA(r);
    mwFreeA(rho);
    mwFreeA(lambda);
    mwFreeA(F);
    mwFreeA(I);
    *rc = NBODY_SUCCESS;
    return grid;
}

NBodySidmJeansGrid* nbSidmJeansBuild(const Potential* pot, SidmBeta law, real rMax, int nR, int nTheta,
                                     real time, NBodyStatus* rc)
{
    NBodySidmJeansGrid* grid = nbSidmJeansBuildSized(pot, law, time, nR, nTheta, SIDM_JEANS_RMIN, rMax,
                                                     0.0, rc);
    if (grid)
    {
        mw_printf("SIDM Jeans grid: edge %g kpc, %d rows (step %.5f in ln r), %d rays (%.4g deg apart); "
                  "the sum past the edge gains nothing after %d-%d points per ray (%d-%d past the edge, "
                  "out to %.3g kpc)\n",
                  rMax, nR, grid->dlnR, nTheta, grid->dTheta * 180.0 / M_PI,
                  grid->nSumMin, grid->nSumMax, grid->nSumMin - nR, grid->nSumMax - nR, grid->rSumMax);
    }
    return grid;
}

/* Fractional grid coordinate in [0, n - 1] split into an index and a weight
 * so that index + 1 stays inside the table. */
static void sidmGridCell(real s, int n, int* idx, real* frac)
{
    if (!(s > 0.0))
    {
        *idx = 0;
        *frac = 0.0;
    }
    else if (s >= (real) (n - 1))
    {
        *idx = n - 2;
        *frac = 1.0;
    }
    else
    {
        *idx = (int) s;
        *frac = s - (real) *idx;
    }
}

/* Bilinear in (ln r, theta) between the four surrounding grid points,
 * with theta = arccos(|z| / r) folding z < 0 onto z > 0. Radii
 * below the first row get the first row and radii beyond the last row get the
 * last row. At r = 0 there is no angle: the disk-plane value of the first row
 * and an isotropic draw (sigma_t = sigma_r). beta is computed exactly at r from
 * the law and the NFW slope gamma = -1 - 2r/(r_s + r), and
 * sigma_t = sigma_r sqrt(1 - beta). Returns TRUE beyond the last row
 * (by more than rounding), so the caller can warn that the edge was used. */
mwbool nbSidmJeansLookup(const NBodySidmJeansGrid* grid, mwvector pos, real* sigmaR, real* sigmaT)
{
    const int nT = grid->nTheta;
    real r = mw_absv(pos);
    real theta, s, a, b, beta;
    int i, k;

    if (!(r > 0.0))
    {
        *sigmaR = grid->sigmaR[nT - 1];
        *sigmaT = *sigmaR;
        return FALSE;
    }

    theta = mw_acos(mw_fmin(1.0, mw_abs(Z(pos)) / r));
    s = (mw_log(r) - grid->lnRmin) / grid->dlnR;
    sidmGridCell(s, grid->nR, &i, &a);
    sidmGridCell(theta / grid->dTheta, nT, &k, &b);

    *sigmaR = (1.0 - a) * (1.0 - b) * grid->sigmaR[i * nT + k]
            + a * (1.0 - b) * grid->sigmaR[(i + 1) * nT + k]
            + (1.0 - a) * b * grid->sigmaR[i * nT + k + 1]
            + a * b * grid->sigmaR[(i + 1) * nT + k + 1];
    beta = nbSidmBeta(grid->law, -1.0 - 2.0 * r / (grid->rs + r));
    *sigmaT = *sigmaR * mw_sqrt(1.0 - beta);
    return s > (real) (grid->nR - 1) + 1.0e-9;
}
