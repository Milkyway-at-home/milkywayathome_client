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
 * equation. Equation numbers refer to the SIDM halo scattering spec
 * (revision 7, 18 Nov 2026).
 *
 * For a steady, non-rotating, spherical halo population with density rho(r)
 * and anisotropy beta(r), in a field with inward acceleration g,
 *
 *     d(rho sigma_r^2)/dr + (2 beta / r) rho sigma_r^2 = -rho g        (Eq. 8)
 *
 * With lambda = integral of 2 beta d ln r (Eq. 10) as integrating factor,
 *
 *     sigma_r^2(r) = e^{-lambda(r)} / rho(r) * integral_r^inf F dr',
 *     F = e^lambda rho g                                               (Eq. 11)
 *
 * rho and beta depend only on r, but the disk makes g depend on height, so
 * each polar angle theta gets its own radial solve with the acceleration
 * along that ray. theta is measured from the Galactic z-axis: theta = 0 points
 * up, theta = 90 deg lies in the disk plane (latitude b = 90 deg - theta).
 * Only the half-plane y = 0, z >= 0 is sampled, which is exact for an
 * axisymmetric potential that is mirror-symmetric about the disk.
 *
 * Accepted limitations: radial Jeans only, with no sigma_r-theta cross term,
 * and each ray's own g with a spherical rho. The spread across angles bounds
 * the error: about 10% at 5 kpc and under 1% beyond 50 kpc.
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
    mwFreeA(grid->beta);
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

NBodySidmJeansGrid* nbSidmJeansBuildSized(const Potential* pot, SidmBeta law, real time,
                                          int nR, int nTheta, real rMin, real rMax,
                                          NBodyStatus* rc)
{
    const real rs = pot->halo.scaleLength;
    NBodySidmJeansGrid* grid;
    real *r, *rho, *lambda, *F, *I;
    int i, k;

    *rc = NBODY_ERROR;
    if (nR < 3 || nTheta < 2 || !(rMin > 0.0) || !(rMax > rMin))
    {
        mw_printf("SIDM Jeans grid: bad size (%d radii, %d angles, %g to %g kpc)\n",
                  nR, nTheta, rMin, rMax);
        return NULL;
    }

    grid = (NBodySidmJeansGrid*) mwCallocA(1, sizeof(NBodySidmJeansGrid));
    r = (real*) mwMallocA(nR * sizeof(real));
    rho = (real*) mwMallocA(nR * sizeof(real));
    lambda = (real*) mwMallocA(nR * sizeof(real));
    F = (real*) mwMallocA(nR * sizeof(real));
    I = (real*) mwMallocA(nR * sizeof(real));
    if (!grid || !r || !rho || !lambda || !F || !I)
        return sidmJeansFail(grid, r, rho, lambda, F, I);

    grid->nR = nR;
    grid->nTheta = nTheta;
    grid->lnRmin = mw_log(rMin);
    grid->dlnR = mw_log(rMax / rMin) / (real) (nR - 1);            /* Eq. 12 */
    grid->dTheta = (0.5 * M_PI) / (real) (nTheta - 1);
    grid->sigmaR = (real*) mwMallocA((size_t) nR * nTheta * sizeof(real));
    grid->beta = (real*) mwMallocA(nR * sizeof(real));
    if (!grid->sigmaR || !grid->beta)
        return sidmJeansFail(grid, r, rho, lambda, F, I);

    /* Radii, halo density, slope gamma (Eq. 17) and beta (Eqs. 18-20). */
    for (i = 0; i < nR; i++)
    {
        mwvector x;
        real gamma;

        r[i] = rMin * mw_exp((real) i * grid->dlnR);
        SET_VECTOR(x, r[i], 0.0, 0.0);
        rho[i] = nbHaloDensity(pot, x);
        if (!(rho[i] > 0.0))
        {
            mw_printf("SIDM Jeans grid: halo density is %g at r = %g kpc\n", rho[i], r[i]);
            return sidmJeansFail(grid, r, rho, lambda, F, I);
        }
        gamma = -1.0 - 2.0 * r[i] / (rs + r[i]);
        grid->beta[i] = nbSidmBeta(law, gamma);
    }

    /* lambda by the trapezoid in ln r (Eq. 21). Only differences of lambda
     * matter, so it starts at 0 on the first radius. */
    lambda[0] = 0.0;
    for (i = 0; i + 1 < nR; i++)
        lambda[i + 1] = lambda[i] + (grid->beta[i] + grid->beta[i + 1]) * grid->dlnR;

    for (k = 0; k < nTheta; k++)
    {
        const real theta = (k == nTheta - 1) ? 0.5 * M_PI : (real) k * grid->dTheta;
        const real sinT = mw_sin(theta);
        const real cosT = mw_cos(theta);
        real n;

        /* Signed inward acceleration along the ray (Eq. 13), so a sign error
         * stops the run instead of hiding. */
        for (i = 0; i < nR; i++)
        {
            mwvector x, a;
            real g;

            SET_VECTOR(x, r[i] * sinT, 0.0, r[i] * cosT);
            a = nbExtAcceleration(pot, x, time);
            g = -mw_dotv(a, x) / r[i];
            if (!(g > 0.0))
            {
                mw_printf("SIDM Jeans grid: inward acceleration is %g at r = %g kpc, "
                          "theta = %g deg; it must be positive\n",
                          g, r[i], theta * 180.0 / M_PI);
                return sidmJeansFail(grid, r, rho, lambda, F, I);
            }
            F[i] = mw_exp(lambda[i]) * rho[i] * g;
        }

        /* Analytic tail beyond the last radius (Eq. 16): F falls as a power
         * law r^-n with n from the last two points, so the integral from
         * r_{N-1} to infinity is F_{N-1} r_{N-1} / (n - 1). If n <= 1 the
         * tail does not converge and is dropped. */
        n = -(mw_log(F[nR - 1]) - mw_log(F[nR - 2])) / grid->dlnR;
        I[nR - 1] = (n > 1.0) ? F[nR - 1] * r[nR - 1] / (n - 1.0) : 0.0;

        /* Walk inward with the trapezoid in l = ln r. dr = r dl, so each
         * slice is r Delta wide, not Delta (Eq. 15). */
        for (i = nR - 2; i >= 0; i--)
            I[i] = I[i + 1] + 0.5 * grid->dlnR * (r[i] * F[i] + r[i + 1] * F[i + 1]);

        for (i = 0; i < nR; i++)
            grid->sigmaR[i * nTheta + k] = mw_sqrt(I[i] * mw_exp(-lambda[i]) / rho[i]);
    }

    mwFreeA(r);
    mwFreeA(rho);
    mwFreeA(lambda);
    mwFreeA(F);
    mwFreeA(I);
    *rc = NBODY_SUCCESS;
    return grid;
}

NBodySidmJeansGrid* nbSidmJeansBuild(const Potential* pot, SidmBeta law, real time, NBodyStatus* rc)
{
    return nbSidmJeansBuildSized(pot, law, time, SIDM_JEANS_NR, SIDM_JEANS_NTHETA,
                                 SIDM_JEANS_RMIN, SIDM_JEANS_RMAX, rc);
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

/* Bilinear in (ln r, theta) between the four surrounding grid points
 * (Eq. 22), with theta = arccos(|z| / r) folding z < 0 onto z > 0. Radii
 * below the first row get the first row and radii beyond the last row get the
 * last row. At r = 0 there is no angle: the disk-plane value of the first row
 * and an isotropic draw (sigma_t = sigma_r). beta is linear in ln r and
 * sigma_t = sigma_r sqrt(1 - beta) (Eq. 23). */
void nbSidmJeansLookup(const NBodySidmJeansGrid* grid, mwvector pos, real* sigmaR, real* sigmaT)
{
    const int nT = grid->nTheta;
    real r = mw_absv(pos);
    real theta, s, a, b, beta;
    int i, k;

    if (!(r > 0.0))
    {
        *sigmaR = grid->sigmaR[nT - 1];
        *sigmaT = *sigmaR;
        return;
    }

    theta = mw_acos(mw_fmin(1.0, mw_abs(Z(pos)) / r));
    s = (mw_log(r) - grid->lnRmin) / grid->dlnR;
    sidmGridCell(s, grid->nR, &i, &a);
    sidmGridCell(theta / grid->dTheta, nT, &k, &b);

    *sigmaR = (1.0 - a) * (1.0 - b) * grid->sigmaR[i * nT + k]
            + a * (1.0 - b) * grid->sigmaR[(i + 1) * nT + k]
            + (1.0 - a) * b * grid->sigmaR[i * nT + k + 1]
            + a * b * grid->sigmaR[(i + 1) * nT + k + 1];
    beta = (1.0 - a) * grid->beta[i] + a * grid->beta[i + 1];
    *sigmaT = *sigmaR * mw_sqrt(1.0 - beta);
}
