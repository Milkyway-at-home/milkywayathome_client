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

/* The table's edge, number of radii and number of angles come from the Lua
 * context (sidmJeansRmax, sidmJeansRows, sidmJeansRays). The radii always start
 * here. Past the edge the integral is carried on along each ray until a step
 * adds nothing to the running sum; if that has not happened by SIDM_JEANS_RCAP
 * the build fails rather than guess. */
#define SIDM_JEANS_RMIN    0.1
#define SIDM_JEANS_RCAP    1.0e20

struct NBodySidmJeansGrid
{
    int nR;             /* radii */
    int nTheta;         /* polar angles, theta measured from the z-axis */
    real lnRmin;
    real dlnR;          /* step in ln r */
    real dTheta;        /* step in theta */
    real* sigmaR;       /* sigma_r at (r_i, theta_k), index i * nTheta + k, kpc/Gyr */
    SidmBeta law;       /* anisotropy law, for beta at the lookup position */
    real rs;            /* halo scale radius, kpc, for the NFW slope gamma */
    int nSumMin;        /* points per ray the sum needed (fewest, most), counted from RMIN */
    int nSumMax;
    real rSumMax;       /* farthest radius the sum reached, kpc */
};

typedef struct NBodySidmJeansGrid NBodySidmJeansGrid;

/* Velocity anisotropy beta for log density slope gamma. */
real nbSidmBeta(SidmBeta law, real gamma);

/* Build the grid for the halo of pot (Halo.nfw or Halo.nfwmass) with the
 * acceleration of the whole potential at time: nR radii from SIDM_JEANS_RMIN
 * to rMax and nTheta polar angles. Prints one line with the grid and how far
 * the sum past the edge had to go. Returns NULL and sets *rc to a fatal status
 * if the inward acceleration is not positive somewhere or the sum does not
 * converge. */
NBodySidmJeansGrid* nbSidmJeansBuild(const Potential* pot, SidmBeta law, real rMax, int nR, int nTheta,
                                     real time, NBodyStatus* rc);

/* Same, with the first radius given and without the printout. rStop <= 0 stops
 * the sum past the edge where it gains nothing; rStop > 0 carries it to that
 * radius instead, which tests use as a reference. */
NBodySidmJeansGrid* nbSidmJeansBuildSized(const Potential* pot, SidmBeta law, real time,
                                          int nR, int nTheta, real rMin, real rMax, real rStop,
                                          NBodyStatus* rc);

void nbSidmJeansFree(NBodySidmJeansGrid* grid);

/* sigma_r and sigma_t at pos, interpolated between grid points.
 * Returns TRUE when pos lies beyond the last radius, where the edge row is used. */
mwbool nbSidmJeansLookup(const NBodySidmJeansGrid* grid, mwvector pos, real* sigmaR, real* sigmaT);

#ifdef __cplusplus
}
#endif

#endif /* _NBODY_SIDM_JEANS_H_ */
