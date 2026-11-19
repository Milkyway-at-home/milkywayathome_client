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

/* Halo velocity widths for SIDM from the radial Jeans equation, on a 2D grid
 * in (ln r, theta). See nbody_sidm_jeans.c for the method. */

#ifndef _NBODY_SIDM_JEANS_H_
#define _NBODY_SIDM_JEANS_H_

#include "nbody_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Grid chosen in the SIDM spec: 256 radii evenly spaced in ln r from 0.1 to
 * 400 kpc, 32 polar angles from the z-axis (theta = 0) to the disk plane
 * (theta = 90 deg), and an analytic tail beyond 400 kpc. */
#define SIDM_JEANS_NR      256
#define SIDM_JEANS_NTHETA  32
#define SIDM_JEANS_RMIN    0.1
#define SIDM_JEANS_RMAX    400.0

struct NBodySidmJeansGrid
{
    int nR;             /* radii */
    int nTheta;         /* polar angles, theta measured from the z-axis */
    real lnRmin;
    real dlnR;          /* Delta in Eq. 12 */
    real dTheta;        /* Delta theta in Eq. 12 */
    real* sigmaR;       /* sigma_r at (r_i, theta_k), index i * nTheta + k, kpc/Gyr */
    real* beta;         /* beta(r_i) */
};

typedef struct NBodySidmJeansGrid NBodySidmJeansGrid;

/* Velocity anisotropy beta for log density slope gamma (Eqs. 18-20). */
real nbSidmBeta(SidmBeta law, real gamma);

/* Build the grid for the halo of pot (Halo.nfw or Halo.nfwmass) with the
 * acceleration of the whole potential at time. Returns NULL and sets *rc to a
 * fatal status if the inward acceleration is not positive somewhere. */
NBodySidmJeansGrid* nbSidmJeansBuild(const Potential* pot, SidmBeta law, real time, NBodyStatus* rc);

/* Same, with the grid size and range given. For tests. */
NBodySidmJeansGrid* nbSidmJeansBuildSized(const Potential* pot, SidmBeta law, real time,
                                          int nR, int nTheta, real rMin, real rMax,
                                          NBodyStatus* rc);

void nbSidmJeansFree(NBodySidmJeansGrid* grid);

/* sigma_r and sigma_t at pos, interpolated between grid points (Eqs. 22-23). */
void nbSidmJeansLookup(const NBodySidmJeansGrid* grid, mwvector pos, real* sigmaR, real* sigmaT);

#ifdef __cplusplus
}
#endif

#endif /* _NBODY_SIDM_JEANS_H_ */
