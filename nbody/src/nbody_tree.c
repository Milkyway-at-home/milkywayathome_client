/* Copyright (c) 1993, 2001 Joshua E. Barnes, Honolulu, HI.
   Copyright 2010 Matthew Arsenault, Travis Desell, Boleslaw
Szymanski, Heidi Newberg, Carlos Varela, Malik Magdon-Ismail and
Rensselaer Polytechnic Institute.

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

#include "nbody_priv.h"
#include "nbody_tree.h"
#include <time.h>

#include <lua.h>
#include <lauxlib.h>
#include "nbody_lua_types.h"
#include "milkyway_util.h"
#include "nbody_density.h"
#include "nbody_sidm_jeans.h"

#if defined(__GNUC__) && !defined(__INTEL_COMPILER)
#pragma GCC diagnostic ignored "-Wfloat-equal"
#endif

/* subIndex: compute subcell index for body p in cell q. */

/* Find the nearest dark-matter neighbors of body p.
 * The neighbor count and interaction radius come from the context.
 * Returns the number of neighbors actually found.
 */
#define SIDM_CUTOFF_RADIUS2(radius) ((radius) * (radius))

/* Warn once per process if more than SIDM_LARGE_STEP_SHARE of the dark-matter
 * particles have a scatter probability above SIDM_LARGE_STEP_PROB in a step. */
#define SIDM_LARGE_STEP_PROB 0.1
#define SIDM_LARGE_STEP_SHARE 0.01
static mwbool sidmWarnedLargeStep = FALSE;

/* Warn once per process if a particle looks up the Jeans grid beyond its edge,
 * where it gets the edge row's sigma_r (too high out there). */
static mwbool sidmWarnedJeansEdge = FALSE;

mwbool nbSidmJeansEdgeWarned(void)
{
    return sidmWarnedJeansEdge;
}

/* Priority queue struct for nearest neighbor calculations */
typedef struct {
    Body** neighbors;
    real* dists;
    int capacity;       /* Neighbors to keep */
    int size;           /* Current number of neighbors */
    real cutoff2;       /* Squared interaction radius */
    real worstDist;     /* Current worst distance in the heap */
} NeighborPQ;

/* Reset a queue whose storage is already allocated for pq->capacity neighbors. */
static void initPQ(NeighborPQ* pq, real cutoff2) {
    for (int i = 0; i < pq->capacity; i++) {
        pq->neighbors[i] = NULL;
        pq->dists[i] = REAL_MAX;
    }
    pq->size = 0;
    pq->cutoff2 = cutoff2;
    /* Prune at the cutoff until the neighbor list is full. */
    pq->worstDist = cutoff2;
}

/* Insert neighbor into priority queue if it's closer than current worst */
static inline void insertNeighbor(NeighborPQ* pq, Body* b, real dist2) {
    /* Dark matter is type -1. Skip light matter (type +1) and empty slots. */
    if (b == NULL || b->bodynode.type > -1) {
        return;
    }
    
    /* If queue isn't full, just add it */
    if (pq->size < pq->capacity) {
        int i = pq->size++;
        pq->neighbors[i] = b;
        pq->dists[i] = dist2;
        
        /* Bubble up */
        while (i > 0) {
            int parent = (i - 1) / 2;
            if (pq->dists[parent] >= pq->dists[i]) break;
            
            /* Swap */
            Body* tempB = pq->neighbors[i];
            pq->neighbors[i] = pq->neighbors[parent];
            pq->neighbors[parent] = tempB;
            
            real tempD = pq->dists[i];
            pq->dists[i] = pq->dists[parent];
            pq->dists[parent] = tempD;
            
            i = parent;
        }
        
        if (pq->size == pq->capacity) {
            pq->worstDist = pq->dists[0]; /* Max-heap, root is largest */
        }
        return;
    }
    
    /* Queue is full, check if new neighbor is better than worst */
    if (dist2 >= pq->worstDist) {
        return;
    }
    
    /* Replace worst neighbor (root of max-heap) */
    pq->neighbors[0] = b;
    pq->dists[0] = dist2;
    
    /* Heapify down */
    int i = 0;
    while (1) {
        int left = 2 * i + 1;
        int right = 2 * i + 2;
        int largest = i;
        
        if (left < pq->capacity && pq->dists[left] > pq->dists[largest]) {
            largest = left;
        }
        if (right < pq->capacity && pq->dists[right] > pq->dists[largest]) {
            largest = right;
        }
        
        if (largest == i) break;
        
        /* Swap */
        Body* tempB = pq->neighbors[i];
        pq->neighbors[i] = pq->neighbors[largest];
        pq->neighbors[largest] = tempB;
        
        real tempD = pq->dists[i];
        pq->dists[i] = pq->dists[largest];
        pq->dists[largest] = tempD;
        
        i = largest;
    }
    
    pq->worstDist = pq->dists[0];
}

/* Optimized bounding box distance calculation */
static inline real boxDistanceSq(const mwvector* pPos, const mwvector* cPos, real halfSize) {
    real dx = mw_fmax(0.0, mw_abs(X(*pPos) - X(*cPos)) - halfSize);
    real dy = mw_fmax(0.0, mw_abs(Y(*pPos) - Y(*cPos)) - halfSize);
    real dz = mw_fmax(0.0, mw_abs(Z(*pPos) - Z(*cPos)) - halfSize);

    return sqr(dx) + sqr(dy) + sqr(dz);
}

/* Recursive search with better pruning */
static void searchNodeOptimized(const NBodyTree* t, const NBodyNode* node,
                                const Body* self, const mwvector* pPos, NeighborPQ* pq, real nodeSize) {
    if (node == NULL) return;
    
    /* Early prune using bounding sphere of node */
    if (isCell(node)) {
        const NBodyCell* c = (const NBodyCell*) node;
        real boxDist2 = boxDistanceSq(pPos, &Pos(c), 0.5 * nodeSize);
        
        if (boxDist2 >= pq->worstDist) {
            return; /* Entire node is too far */
        }
        
        /* Search children in order of increasing minimum distance */
        const NBodyNode* children[NSUB];
        real childDists[NSUB];
        int childCount = 0;
        
        /* Collect valid children and compute their distances */
        for (int i = 0; i < NSUB; i++) {
            NBodyNode* child = Subp(c)[i];
            if (child) {
                children[childCount] = child;
                if (isCell(child)) {
                    /* For cells, use bounding box distance */
                    childDists[childCount] = boxDistanceSq(pPos, &Pos(child), 0.25 * nodeSize);
                } else {
                    /* For bodies, compute actual distance */
                    childDists[childCount] = mw_sqrv(mw_subv(Pos(child), *pPos));
                }
                childCount++;
            }
        }
        
        /* Sort children by distance (simple insertion sort for small NSUB=8) */
        for (int i = 1; i < childCount; i++) {
            int j = i;
            while (j > 0 && childDists[j-1] > childDists[j]) {
                /* Swap distances */
                real tempDist = childDists[j-1];
                childDists[j-1] = childDists[j];
                childDists[j] = tempDist;
                
                /* Swap children */
                const NBodyNode* tempChild = children[j-1];
                children[j-1] = children[j];
                children[j] = tempChild;
                j--;
            }
        }
        
        /* Search closest children first (better pruning) */
        for (int i = 0; i < childCount; i++) {
            if (childDists[i] >= pq->worstDist) {
                break; /* Remaining children are even farther */
            }
            searchNodeOptimized(t, children[i], self, pPos, pq, 0.5 * nodeSize);
        }
    } 
    else if (isBody(node)) {
        const Body* b = (const Body*) node;
        
        /* Keep dark matter only (type -1). Skip the particle itself. */
        if (b == self || b->bodynode.type > -1) {
            return;
        }
        
        /* Compute squared distance */
        real dist2 = mw_sqrv(mw_subv(Pos(b), *pPos));
        if (dist2 > pq->cutoff2) {
            return;   /* outside the interaction radius */
        }

        insertNeighbor(pq, (Body*)b, dist2);
    }
}

/* Main function to find nearest neighbors */
static int nbNearestNeighborsOptimized(const NBodyTree* t, const Body* p, Body** out, NeighborPQ* pq, real cutoff2) {
    mwvector pPos = Pos(p);
    
    initPQ(pq, cutoff2);
    
    /* Start recursive search from root */
    searchNodeOptimized(t, (const NBodyNode*)t->root, p, &pPos, pq, t->rsize);
    
    /* Copy to output array */
    for (int i = 0; i < pq->size; i++) {
        out[i] = pq->neighbors[i];
    }
    
    return pq->size;
}

/* Box-Muller transform to generate a standard normal random variable.
 * mwXrandom draws from the open interval (0, 1), so the log is finite. */
static real sidmUnitGaussian(dsfmt_t* prng)
{
    real u1 = (real) mwXrandom(prng, 0.0, 1.0);
    real u2 = (real) mwXrandom(prng, 0.0, 1.0);
    return mw_sqrt(-2.0 * mw_log(u1)) * mw_cos(2.0 * M_PI * u2);
}

/* Uniform direction. Same rejection sampling the mixed-dwarf position draw uses. */
static mwvector sidmRandomDirection(dsfmt_t* prng)
{
    mwvector vec;
    real r2;

    do {
        vec = mwRandomUnitPoint(prng);
        r2 = mw_sqrv(vec);
    } while (r2 > 1.0 || r2 == 0.0);

    mw_incmulvs(vec, inv(mw_sqrt(r2)));
    return vec;
}

/* Isothermal path: 1D dispersion of a flat rotation curve at this
 * particle. Circular speed is the square root of (inward Milky Way acceleration
 * times the distance from the galactic center). Dispersion is that speed
 * divided by the square root of 2. A null potential returns 0 and does not read
 * the unset potential. A position at the origin has no direction, so it
 * returns 0. */
static real sidmHaloSigma(const NBodyCtx* ctx, mwvector pos, real time)
{
    real limit;
    real rTrue;
    real r;
    mwvector acc;
    real inward;

    if (ctx->potentialType != EXTERNAL_POTENTIAL_DEFAULT)
        return 0.0;

    /* Same floor nbExtAcceleration uses for the spherical radius. */
    limit = mw_pow(2.0, -8.0);
    rTrue = mw_absv(pos);
    if (!(rTrue > 0.0))
        return 0.0;

    r = (rTrue <= limit) ? limit : rTrue;
    acc = nbExtAcceleration(&ctx->pot, pos, time);
    inward = mw_abs(mw_dotv(acc, pos)) / rTrue;
    if (!(inward > 0.0))
        return 0.0;

    return mw_sqrt(inward * r / 2.0);
}

/* Radial and tangential widths of the halo velocity distribution at pos
 * from the path sidmDispersion chooses:
 *   constant:   sigma_r = sigma_t = sidmVelDisp
 *   isothermal: sigma_r = sigma_t = sqrt(r g / 2)
 *   jeans:      sigma_r from the grid, sigma_t = sigma_r sqrt(1 - beta)
 * Returns 0 for both where there is no halo channel. Returns TRUE only when the
 * jeans lookup fell beyond the grid's edge. */
static mwbool sidmHaloWidths(const NBodyCtx* ctx, const NBodySidmJeansGrid* jeans,
                             mwvector pos, real time, real* sigmaR, real* sigmaT)
{
    mwbool beyondEdge = FALSE;

    *sigmaR = 0.0;
    *sigmaT = 0.0;

    switch (ctx->sidmDispersion)
    {
        case SidmDispersionConstant:
            *sigmaR = ctx->sidmVelDisp;
            *sigmaT = ctx->sidmVelDisp;
            break;

        case SidmDispersionJeans:
            if (jeans)
                beyondEdge = nbSidmJeansLookup(jeans, pos, sigmaR, sigmaT);
            break;

        case SidmDispersionIsothermal:
            *sigmaR = sidmHaloSigma(ctx, pos, time);
            *sigmaT = *sigmaR;
            break;

        case InvalidSidmDispersion:
        default:
            mw_fail("Invalid sidmDispersion %d\n", (int) ctx->sidmDispersion);
    }
    return beyondEdge;
}

/* One halo partner velocity u: w is three standard normals, and
 * u = sigma_t w + (sigma_r - sigma_t)(w . rhat) rhat. Along rhat this is
 * sigma_r w_r; across rhat it is sigma_t times a 2D standard normal. It needs
 * no angles, so it also works on the z-axis. At the origin
 * there is no rhat, and the draw is isotropic with sigma_r. */
mwvector nbSidmDrawHaloVelocity(dsfmt_t* prng, mwvector pos, real sigmaR, real sigmaT)
{
    mwvector w;
    real r;
    real wr;
    mwvector rhat;
    mwvector u;

    SET_VECTOR(w, sidmUnitGaussian(prng), sidmUnitGaussian(prng), sidmUnitGaussian(prng));

    r = mw_absv(pos);
    if (!(r > 0.0))
    {
        return mw_mulvs(w, sigmaR);
    }

    rhat = mw_mulvs(pos, inv(r));
    wr = mw_dotv(w, rhat);
    SET_VECTOR(u,
               sigmaT * X(w) + (sigmaR - sigmaT) * wr * X(rhat),
               sigmaT * Y(w) + (sigmaR - sigmaT) * wr * Y(rhat),
               sigmaT * Z(w) + (sigmaR - sigmaT) * wr * Z(rhat));
    return u;
}

/* Halo kick with the same u that set the halo probability. The halo
 * partner has the particle's mass, the scatter is elastic and isotropic in the
 * center-of-mass frame, and only the simulation particle changes. Returns the
 * kinetic energy the particle lost to the halo,
 * 1/2 m (|v|^2 - |v'|^2), in SMU (kpc/Gyr)^2. A negative value means a fast
 * halo particle heated it. Baryons do not scatter. */
real nbSidmHaloKick(Body* p, dsfmt_t* prng, mwvector u)
{
    mwvector v = Vel(p);
    real v2Before = mw_sqrv(v);
    mwvector dir;
    real rel;
    mwvector vNew;

    if (p->bodynode.type > -1)
        return 0.0;

    dir = sidmRandomDirection(prng);
    rel = mw_distv(v, u);

    SET_VECTOR(vNew,
               0.5 * (X(v) + X(u)) + 0.5 * rel * X(dir),
               0.5 * (Y(v) + Y(u)) + 0.5 * rel * Y(dir),
               0.5 * (Z(v) + Z(u)) + 0.5 * rel * Z(dir));
    Vel(p) = vNew;

    return 0.5 * Mass(p) * (v2Before - mw_sqrv(vNew));
}

/* SIDM supports the Milky Way potential with an NFW halo (Halo.nfw or
 * Halo.nfwmass), or no potential at all, which has no halo channel. */
static NBodyStatus sidmCheckPotential(const NBodyCtx* ctx)
{
    switch (ctx->potentialType)
    {
        case EXTERNAL_POTENTIAL_NONE:
            return NBODY_SUCCESS;

        case EXTERNAL_POTENTIAL_DEFAULT:
            if (ctx->pot.halo.type == NFWHalo || ctx->pot.halo.type == NFWMassHalo)
                return NBODY_SUCCESS;
            mw_printf("SIDM is not supported for this halo (%s). SIDM needs Halo.nfw or Halo.nfwmass.\n",
                      showHaloT(ctx->pot.halo.type));
            return NBODY_USER_ERROR;

        case EXTERNAL_POTENTIAL_CUSTOM_LUA:
        default:
            mw_printf("SIDM is not supported with a Lua function potential. "
                      "Use Potential.create with Halo.nfw or Halo.nfwmass, or no potential.\n");
            return NBODY_USER_ERROR;
    }
}

/* Elastic scatter of two dark-matter particles. Momentum and kinetic energy
 * of the pair are conserved. The relative-velocity direction is randomized.
 * A baryon (type greater than -1) is refused. */
static void sidmNeighborScatter(Body* a, Body* b, dsfmt_t* prng)
{
    real m1 = Mass(a);
    real m2 = Mass(b);
    real msum = m1 + m2;
    if (a->bodynode.type > -1 || b->bodynode.type > -1 || !(msum > 0.0))
        return;

    mwvector v1 = Vel(a);
    mwvector v2 = Vel(b);
    real invMass = inv(msum);
    mwvector dir = sidmRandomDirection(prng);
    real rel = mw_distv(v1, v2);
    real w1 = m2 * invMass * rel;
    real w2 = m1 * invMass * rel;

    mwvector n1;
    mwvector n2;
    SET_VECTOR(n1,
               (m1 * X(v1) + m2 * X(v2)) * invMass + w1 * X(dir),
               (m1 * Y(v1) + m2 * Y(v2)) * invMass + w1 * Y(dir),
               (m1 * Z(v1) + m2 * Z(v2)) * invMass + w1 * Z(dir));
    SET_VECTOR(n2,
               (m1 * X(v1) + m2 * X(v2)) * invMass - w2 * X(dir),
               (m1 * Y(v1) + m2 * Y(v2)) * invMass - w2 * Y(dir),
               (m1 * Z(v1) + m2 * Z(v2)) * invMass - w2 * Z(dir));
    Vel(a) = n1;
    Vel(b) = n2;
}

/* One SIDM turn for dark-matter particle p: find its neighbors, add up the
 * channel probabilities, and scatter with at most one partner (a neighbor or
 * the halo). Returns 0 for no scatter, 1 for a neighbor, 2 for the halo.
 * *probOut is P_i, *foundOut the number of neighbors found,
 * *haloDeltaE the energy the particle lost to the halo (else 0), and
 * *beyondEdge whether its Jeans lookup fell beyond the grid's edge. */
static int sidmScatterParticle(const NBodyTree* t, Body* p, const NBodyCtx* ctx,
                               const NBodySidmJeansGrid* jeans,
                               NeighborPQ* pq, Body** neighbors, real* channelProb,
                               dsfmt_t* prng, Body* bodytab, int nbody, int* scattered,
                               real time, real* probOut, int* foundOut, real* haloDeltaE,
                               mwbool* beyondEdge) {
    const int capacity = pq->capacity;
    const real cutoff = ctx->sidmRadius;
    int found = nbNearestNeighborsOptimized(t, p, neighbors, pq, SIDM_CUTOFF_RADIUS2(cutoff));

    const mwvector pos0 = Pos(p);

    *probOut = 0.0;
    *foundOut = found;
    *haloDeltaE = 0.0;
    *beyondEdge = FALSE;

    /* Sphere centered on this particle. A full neighbor list uses the
     * farthest neighbor, which is the smallest sphere that contains this
     * particle and those neighbors. A short list means the search stopped
     * at the interaction radius, so the sphere has radius h. */
    real sphereRadius = 0.0;
    if (found > 0) {
        if (found == capacity) {
            real maxDistanceSq = 0.0;
            int k;
            for (k = 0; k < found; k++) {
                if (pq->dists[k] > maxDistanceSq)
                    maxDistanceSq = pq->dists[k];
            }
            sphereRadius = mw_sqrt(maxDistanceSq);
        } else {
            sphereRadius = cutoff;
        }
    }
    const real volume = PI_4_3 * cube(sphereRadius);

    /* A sphere stretched to just reach the k-th neighbor has that neighbor on
     * its edge, so k masses over its volume overestimate the density by
     * k/(k-1) (3% at k = 32). A full list counts (k-1)/k of each share. A
     * short list has the fixed radius h and is not corrected. */
    const real shareScale = (found == capacity && capacity > 1)
                          ? (real) (capacity - 1) / (real) capacity
                          : 1.0;

    /* Halo channel. Halo density comes from the analytic profile at this
     * position; a null potential has no halo channel and draws nothing, so its
     * random sequence is unchanged. Otherwise one halo velocity u is drawn.
     * It sets the halo probability (not halved: halo
     * particles never take a turn) and, if the halo channel wins, the kick.
     * Partners are then distributed as f(u)|v - u|, as in a real gas. */
    const mwvector p_vel = Vel(p);
    const real cross_section = ctx->sidmCrossSection;
    const real dt = ctx->timestep;
    real halo_probability = 0.0;
    mwvector haloVel = ZERO_VECTOR;

    if (ctx->potentialType == EXTERNAL_POTENTIAL_DEFAULT) {
        real rhoHalo = nbHaloDensity(&ctx->pot, pos0);
        real sigmaR, sigmaT;
        *beyondEdge = sidmHaloWidths(ctx, jeans, pos0, time, &sigmaR, &sigmaT);
        if (rhoHalo > 0.0 && sigmaR > 0.0) {
            haloVel = nbSidmDrawHaloVelocity(prng, pos0, sigmaR, sigmaT);
            halo_probability = cross_section * rhoHalo * mw_distv(p_vel, haloVel) * dt;
        }
    }

    /* Neighbor channels. Each neighbor j carries its own share of the
     * local density, m_j / V, so the shares add up to the density once
     * (Koda & Shapiro 2011). Every pair can be started from either side, by
     * i's turn or by j's, so the pair probability is halved:
     * p_ij = 1/2 kappa (m_j / V) |v_i - v_j| dt. The halo channel above is not
     * halved, because halo particles never take a turn. A neighbor that already
     * scattered this step is left out of S and out of the choice. */
    real S = 0.0;
    int i;
    for (i = 0; i < found; i++) {
        channelProb[i] = 0.0;
        if (neighbors[i] == NULL || !(volume > 0.0)) continue;

        Body* nb = neighbors[i];
        int nbIndex = (int) (nb - bodytab);
        if (nbIndex >= 0 && nbIndex < nbody && scattered[nbIndex])
            continue;

        real rel_speed = mw_distv(Vel(nb), p_vel);
        real p_n = 0.5 * cross_section * (shareScale * Mass(nb) / volume) * rel_speed * dt;
        if (p_n > 0.0) {
            channelProb[i] = p_n;
            S += p_n;
        }
    }
    if (halo_probability > 0.0)
        S += halo_probability;

    /* Expected number of scatters S in the step; the chance of at least one is
     * P = 1 - exp(-S). Draw xi in [0, 1): xi > P is no scatter.
     * Otherwise channel c is chosen with probability p_c / S: the first c whose
     * running sum of p_c / S * P passes xi. */
    const real P = 1.0 - mw_exp(-S);
    *probOut = P;

    int channel = -1;
    if (S > 0.0) {
        real xi = (real) mwXrandom(prng, 0.0, 1.0);
        if (xi <= P) {
            real cumulative = 0.0;
            int lastChannel = -1;
            for (i = 0; i < found; i++) {
                if (!(channelProb[i] > 0.0)) continue;
                cumulative += channelProb[i] / S * P;
                lastChannel = i;
                if (cumulative > xi) {
                    channel = i;
                    break;
                }
            }
            if (channel < 0 && halo_probability > 0.0) {
                cumulative += halo_probability / S * P;
                lastChannel = -2;
                if (cumulative > xi)
                    channel = -2;
            }
            /* Rounding at xi == P lands on the last eligible channel. */
            if (channel < 0)
                channel = lastChannel;
        }
    }

    if (channel >= 0) {
        /* Pair kick. Both particles are flagged and take no further
         * part this step. */
        Body* partner = neighbors[channel];
        int selfIndex = (int) (p - bodytab);
        int partnerIndex = (int) (partner - bodytab);
        sidmNeighborScatter(p, partner, prng);
        if (selfIndex >= 0 && selfIndex < nbody)
            scattered[selfIndex] = 1;
        if (partnerIndex >= 0 && partnerIndex < nbody)
            scattered[partnerIndex] = 1;
        return 1;
    }
    if (channel == -2) {
        /* Halo kick with the u that set the halo probability. */
        int selfIndex = (int) (p - bodytab);
        *haloDeltaE = nbSidmHaloKick(p, prng, haloVel);
        if (selfIndex >= 0 && selfIndex < nbody)
            scattered[selfIndex] = 2;
        return 2;
    }
    return 0;
}

static inline int nbSubIndex(Body* p, NBodyCell* q)
{
    int ind = 0;

    /* accumulate subcell index */
    /* loop over dimensions */
    if (X(Pos(q)) <= X(Pos(p)))     /* if beyond midpoint */
        ind += NSUB >> (0 + 1);     /* skip over subcells */

    if (Y(Pos(q)) <= Y(Pos(p)))
        ind += NSUB >> (1 + 1);

    if (Z(Pos(q)) <= Z(Pos(p)))
        ind += NSUB >> (2 + 1);

    return ind;
}

static inline void nbIncAddNBodyQuadMatrix(NBodyQuadMatrix* RESTRICT a, NBodyQuadMatrix* RESTRICT b)
{
    a->xx += b->xx;
    a->xy += b->xy;
    a->xz += b->xz;

    a->yy += b->yy;
    a->yz += b->yz;

    a->zz += b->zz;
}

/* hackQuad: descend tree, evaluating quadrupole moments.  Note that this
 * routine is coded so that the Subp() and Quad() components of a cell can
 * share the same memory locations.
 */
static void hackQuad(NBodyCell* p)
{
    unsigned int ndesc, i;
    NBodyNode* desc[NSUB];
    NBodyNode* q;
    mwvector dr = ZERO_VECTOR;
    real drsq;
    NBodyQuadMatrix quad = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };

    ndesc = 0;                                  /* count occupied subnodes  */
    for (i = 0; i < NSUB; ++i)                  /* loop over all subnodes   */
    {
        if (Subp(p)[i] != NULL)                 /* if this one's occupied   */
        {
            desc[ndesc++] = Subp(p)[i];         /* copy it to safety        */
        }
    }

    for (i = 0; i < ndesc; ++i)                 /* loop over real subnodes  */
    {
        q = desc[i];                            /* access each one in turn  */
        if (isCell(q))                          /* if it's also a cell      */
        {
            hackQuad((NBodyCell*) q);           /* then process it first    */
        }

        dr = mw_subv(Pos(q), Pos(p));           /* find displacement vect.  */
        drsq = mw_sqrv(dr);                     /* and dot prod. (dr . dr)  */

        /* Outer product scaled by 3, then subtract drsq off the
         * diagonal to form quad moment*/
        {
            real m = Mass(q);   /* from CM of subnode */

            quad.xx = m * (3.0 * (X(dr) * X(dr)) - drsq);
            quad.xy = m * (3.0 * (X(dr) * Y(dr)));
            quad.xz = m * (3.0 * (X(dr) * Z(dr)));

            quad.yy = m * (3.0 * (Y(dr) * Y(dr)) - drsq);
            quad.yz = m * (3.0 * (Y(dr) * Z(dr)));

            quad.zz = m * (3.0 * (Z(dr) * Z(dr)) - drsq);
        }

        if (isCell(q)) /* if subnode is cell       */
        {
            nbIncAddNBodyQuadMatrix(&quad, &Quad(q));     /* then include its moment  */
        }

        nbIncAddNBodyQuadMatrix(&Quad(p), &quad); /* increment moment of cell */
    }
}


/* threadTree: do a recursive treewalk starting from node p,
 * with next stop n, installing Next and More links.
 */
static void threadTree(NBodyNode* p, NBodyNode* n)
{
    unsigned int ndesc, i;
    NBodyNode* desc[NSUB+1];

    Next(p) = n;                                /* link to next node */
    if (isCell(p))                              /* any children to thread? */
    {
        ndesc = 0;                              /* count extant children */
        for (i = 0; i < NSUB; ++i)              /* loop over subnodes */
        {
            if (Subp(p)[i] != NULL)             /* found a live one? */
            {
                desc[ndesc++] = Subp(p)[i];     /* store in table */
            }
        }
        More(p) = desc[0];                      /* link to first child */
        desc[ndesc] = n;                        /* end table with next */
        for (i = 0; i < ndesc; i++)             /* loop over children */
        {
            threadTree(desc[i], desc[i + 1]);     /* thread each w/ next */
        }
    }
}

/* expandBox: find range of coordinate values (with respect to root)
 * and expand root cell to fit. The size is doubled at each step to
 * take advantage of exact representation of powers of two.
 */
static void expandBox(NBodyTree* t, const Body* btab, int nbody)
{
    real xyzmax;
    const Body* p;
    const NBodyCell* root = t->root;

    assert(t->rsize > 0.0);

    xyzmax = 0.0;
    for (p = btab; p < btab + nbody; ++p)
    {
        xyzmax = mw_fmax(xyzmax, mw_abs(X(Pos(p)) - X(Pos(root))));
        xyzmax = mw_fmax(xyzmax, mw_abs(Y(Pos(p)) - Y(Pos(root))));
        xyzmax = mw_fmax(xyzmax, mw_abs(Z(Pos(p)) - Z(Pos(root))));
    }

    while (t->rsize < 2.0 * xyzmax)
    {
        t->rsize *= 2.0;
    }
}

/* makecell: return pointer to free cell. */
static NBodyCell* nbMakeCell(NBodyState* st, NBodyTree* t)
{
    NBodyCell* c;

    if (st->freeCell == NULL)                   /* no free cells left? */
    {
        c = (NBodyCell*) mwMallocA(sizeof(*c)); /* allocate a new one */
    }
    else                                        /* use existing free cell */
    {
        c = (NBodyCell*) st->freeCell;          /* take one on front */
        st->freeCell = Next(c);                 /* go on to next one */
    }
    Type(c) = CELL(0);                          /* initialize cell type */
    More(c) = NULL;
    memset(&c->stuff, 0, sizeof(c->stuff));     /* empty sub cells */
    t->cellUsed++;                              /* count one more cell */
    return c;
}

/* reclaim cells in tree, prepare to build new one. */
static void nbNewTree(NBodyState* st, NBodyTree* t)
{
    NBodyNode* p = (NBodyNode*) t->root;              /* start with the root */

    while (p != NULL)                       /* loop scanning tree */
    {
        if (isCell(p))                      /* found cell to free? */
        {
            Next(p) = st->freeCell;         /* link to front of */
            st->freeCell = p;               /* ...existing list */
            p = More(p);                    /* scan down tree */
        }
        else                                /* skip over bodies */
        {
            p = Next(p);                    /* go on to next */
        }
    }

    t->cellUsed = 0;   /* init count of cells, levels */
    t->maxDepth = 0;

    t->root = nbMakeCell(st, t);      /* allocate the root cell */
    mw_zerov(Pos(t->root));           /* initialize the midpoint */
}


ALWAYS_INLINE
static inline real calcOffset(real pPos, real qPos, real qsize)
{
    /* offset from parent */
    return qPos + 0.25 * (pPos < qPos ? -qsize : qsize);
}

ALWAYS_INLINE
static inline void nbInitMidpoint(NBodyCell* c, const Body* p, const NBodyCell* q, real qsize)
{
    X(Pos(c)) = calcOffset(X(Pos(p)), X(Pos(q)), qsize);
    Y(Pos(c)) = calcOffset(Y(Pos(p)), Y(Pos(q)), qsize);
    Z(Pos(c)) = calcOffset(Z(Pos(p)), Z(Pos(q)), qsize);
}

/* loadBody: descend tree and insert body p in appropriate place. */
static void nbLoadBody(NBodyState* st, NBodyTree* t, Body* p)
{
    NBodyCell* q;
    NBodyCell* c;
    size_t qind;
    unsigned int lev;
    real qsize;

    q = t->root;                                /* start with tree t.root */
    qind = nbSubIndex(p, q);                    /* get index of subcell */
    qsize = t->rsize;                           /* keep track of cell size */
    lev = 0;                                    /* count levels descended */
    while (Subp(q)[qind] != NULL)               /* loop descending tree */
    {
        if (qsize <= REAL_EPSILON)
        {
            if (!t->structureError)
            {
                mw_printf("qsize (= %.15f) <= epsilon at level %u (initial root = %.15f)\n", qsize, lev, t->rsize);
                t->structureError = TRUE;
            }
            return;
        }

        if (isBody(Subp(q)[qind]))              /* reached a "leaf"? */
        {
            c = nbMakeCell(st, t);             /* allocate new cell */
            nbInitMidpoint(c, p, q, qsize);    /* initialize midpoint */

            Subp(c)[nbSubIndex((Body*) Subp(q)[qind], c)] = Subp(q)[qind];
            /* put body in cell */
            Subp(q)[qind] = (NBodyNode*) c;    /* link cell in tree */
        }
        q = (NBodyCell*) Subp(q)[qind];   /* advance to next level */
        qind = nbSubIndex(p, q);          /* get index to examine */
        qsize *= 0.5;                     /* shrink current cell */
        ++lev;                            /* count another level */
    }
    Subp(q)[qind] = (NBodyNode*) p;            /* found place, store p */
    t->maxDepth = MAX(t->maxDepth, lev);  /* remember maximum level */
}

ALWAYS_INLINE
static inline real bmax2Inc(real cmPos, real pPos, real psize)
{
    real dmin;
    dmin = cmPos - (pPos - 0.5 * psize);         /* dist from 1st corner */
    return sqr(mw_fmax(dmin, psize - dmin));      /* sum max distance^2 */
}

ALWAYS_INLINE
static inline real calcSW93MaxDist2(const NBodyCell* p, const mwvector cmpos, real psize)
{
    real bmax2;

    /* compute max distance^2 */
    /* loop over dimensions */
    bmax2 = bmax2Inc(X(cmpos), X(Pos(p)), psize);
    bmax2 += bmax2Inc(Y(cmpos), Y(Pos(p)), psize);
    bmax2 += bmax2Inc(Z(cmpos), Z(Pos(p)), psize);

    return bmax2;
}

/* assign critical radius for cell p, using center-of-mass position
 * cmpos and cell size psize. */
static inline real findRCrit(const NBodyCtx* ctx, const NBodyCell* p, real treeRSize, mwvector cmpos, real psize)
{
    real rc, bmax2;

    if (mw_unlikely(ctx->theta == 0.0))
    {
        /* Do an exact force calculation by always opening cells */
        rc = 2.0 * treeRSize;
        return sqr(rc);
    }

    /* return square of radius */
    switch (ctx->criterion)
    {
        case TreeCode:
            /* use size plus offset */
            rc = psize / ctx->theta + mw_distv(cmpos, Pos(p));
            return sqr(rc);

        case SW93:                           /* use S&W's criterion? */
            /* compute max distance^2 */
            bmax2 = calcSW93MaxDist2(p, cmpos, psize);
            return bmax2 / sqr(ctx->theta);      /* using max dist from cm */

        case BH86:                          /* use old BH criterion? */
            rc = psize / ctx->theta;        /* using size of cell */
            return sqr(rc);

        case InvalidCriterion:
        case Exact: /* Uses separate path */
        default:
            rc = 0.0; /* Stop clang static analysis warning */
            mw_fail("Invalid criterion: %s (%d)\n", showCriterionT(ctx->criterion), ctx->criterion);
	    return 0.0;
    }
}

static inline void nbCheckTreeDim(NBodyTree* tree, real pPos, real cmPos, real halfPsize)
{
    /* CHECKME: Precision: This gets angry as N gets big, and the divisions get small */
    if (   cmPos < pPos - halfPsize       /* if out of bounds */
        || cmPos > pPos + halfPsize)      /* in either direction */
    {
        if (!tree->structureError)
        {
            /* Only print if we don't know about the error
             * already. The error will be caught later and this
             * otherwise could print a lot of noise */
            tree->structureError = TRUE;
        }
    }
}

static inline void nbCheckTreeStructure(NBodyTree* tree, const mwvector pPos, const mwvector cmPos, const real psize)
{
    real halfPsize = 0.5 * psize;

    nbCheckTreeDim(tree, X(pPos), X(cmPos), halfPsize);
    nbCheckTreeDim(tree, Y(pPos), Y(cmPos), halfPsize);
    nbCheckTreeDim(tree, Z(pPos), Z(cmPos), halfPsize);
}


/* hackCofM: descend tree finding center-of-mass coordinates and
 * setting critical cell radii.
 */
static void hackCofM(const NBodyCtx* ctx, NBodyTree* tree, NBodyCell* p, real psize)
{
    int i;
    NBodyNode* q;
    mwvector cmpos = ZERO_VECTOR;                /* init center of mass */

    assert(psize >= REAL_EPSILON);

    Mass(p) = 0.0;                              /* init total mass... */
    for (i = 0; i < NSUB; ++i)                  /* loop over subnodes */
    {
        if ((q = Subp(p)[i]) != NULL)           /* does subnode exist? */
        {
            if (isCell(q))                     /* and is it a cell? */
            {
                hackCofM(ctx, tree, (NBodyCell*) q, 0.5 * psize); /* find subcell cm */
            }

            Mass(p) += Mass(q);                       /* sum total mass */
                                                      /* weight pos by mass */
            mw_incaddv_s(cmpos, Pos(q), Mass(q));     /* sum c-of-m position */
        }
    }

    if (Mass(p) > 0.0)                          /* usually, cell has mass   */
    {
        mw_incdivs(cmpos, Mass(p));            /* so find c-of-m position  */
    }
    else                                        /* but if no mass inside    */
    {
        cmpos = Pos(p);                /* use geo. center for now  */
    }

    nbCheckTreeStructure(tree, Pos(p), cmpos, psize);

    Rcrit2(p) = findRCrit(ctx, p, tree->rsize, cmpos, psize);            /* set critical radius */
    Pos(p) = cmpos;             /* and center-of-mass pos */
}

/* Load bodies into a new tree. Cell positions are still geometric centers.
 * hackCofM() replaces those centers, so the neighbor search must run first.
 */
static NBodyStatus nbLoadTree(NBodyState* st)
{
    Body* p;
    const Body* endp = st->bodytab + st->nbody;
    NBodyTree* t = &st->tree;

    nbNewTree(st, t);                                /* flush existing tree, etc */

    expandBox(t, st->bodytab, st->nbody);            /* and expand cell to fit */
    for (p = st->bodytab; p < endp; p++)             /* loop over bodies... */
    {
        if (Mass(p) != 0.0)                  /* exclude test particles */
            nbLoadBody(st, t, p);              /* and insert into tree */
    }

    if (st->tree.structureError)
        return NBODY_TREE_STRUCTURE_ERROR;

    return NBODY_SUCCESS;
}

/* Neighbor search at the start of a step, before velocity Verlet.
 * The tree left by the previous force evaluation has center-of-mass
 * positions, so this builds a geometric tree and does not keep it.
 */
NBodyStatus nbSidmNeighbors(const NBodyCtx* ctx, NBodyState* st)
{
    NBodyStatus rc;
    int i;

    if (!ctx->useSIDM)
        return NBODY_SUCCESS;

    /* The potential does not exist when the Lua context is read, and a resumed
     * run skips setup, so the halo is checked here, where every run passes. */
    rc = sidmCheckPotential(ctx);
    if (nbStatusIsFatal(rc))
        return rc;

    /* The Jeans grid is built once per run, at its first SIDM step, from the
     * acceleration at that time. A null potential builds nothing. */
    if (ctx->sidmDispersion == SidmDispersionJeans
        && ctx->potentialType == EXTERNAL_POTENTIAL_DEFAULT
        && st->sidmJeans == NULL)
    {
        st->sidmJeans = nbSidmJeansBuild(&ctx->pot, ctx->sidmBeta, ctx->sidmJeansRmax,
                                         (int) ctx->sidmJeansRows, (int) ctx->sidmJeansRays,
                                         st->step * ctx->timestep - st->previousForwardTime, &rc);
        if (st->sidmJeans == NULL)
            return nbStatusIsFatal(rc) ? rc : NBODY_ERROR;
    }

    rc = nbLoadTree(st);
    if (nbStatusIsFatal(rc))
        return rc;

    /* The search uses child pointers and geometric centers. These links exist
     * so the next nbNewTree can return every cell to the free list. */
    threadTree((NBodyNode*) st->tree.root, NULL);

    {
        NeighborPQ pq;
        Body** neighbors;
        real* channelProb;
        int* order;
        int* scattered;
        int capacity = (int) ctx->sidmNeighbors;
        int nDark = 0;
        int nLargeP = 0;
        int nBeyondEdge = 0;
        real rBeyondEdge = 0.0;

        /* Per-body diagnostics for the body output, kept on the state. */
        if (st->sidmScattered == NULL) {
            st->sidmScattered = (int*) mwCallocA((size_t) st->nbody, sizeof(int));
            st->sidmScatterProb = (real*) mwCallocA((size_t) st->nbody, sizeof(real));
            st->sidmNeighborCount = (int*) mwCallocA((size_t) st->nbody, sizeof(int));
            st->sidmHaloDeltaE = (real*) mwCallocA((size_t) st->nbody, sizeof(real));
            if (!st->sidmScattered || !st->sidmScatterProb || !st->sidmNeighborCount || !st->sidmHaloDeltaE)
                return NBODY_ERROR;
        }
        /* Dark matter starts at -1 for P and the neighbor count; its own turn
         * overwrites them. One hit as a partner before its turn never takes
         * it and keeps -1. Baryons never take a turn and stay at 0. */
        for (i = 0; i < st->nbody; i++) {
            mwbool dark = st->bodytab[i].bodynode.type <= -1;
            st->sidmScattered[i] = 0;
            st->sidmScatterProb[i] = dark ? -1.0 : 0.0;
            st->sidmNeighborCount[i] = dark ? -1 : 0;
            st->sidmHaloDeltaE[i] = 0.0;
        }
        scattered = st->sidmScattered;

        pq.capacity = capacity;
        pq.neighbors = (Body**) mwCallocA((size_t) capacity, sizeof(Body*));
        pq.dists = (real*) mwMallocA((size_t) capacity * sizeof(real));
        neighbors = (Body**) mwCallocA((size_t) capacity, sizeof(Body*));
        channelProb = (real*) mwMallocA((size_t) capacity * sizeof(real));
        order = (int*) mwMallocA((size_t) st->nbody * sizeof(int));
        if (pq.neighbors == NULL || pq.dists == NULL || neighbors == NULL || channelProb == NULL || order == NULL)
        {
            mwFreeA(pq.neighbors);
            mwFreeA(pq.dists);
            mwFreeA(neighbors);
            mwFreeA(channelProb);
            mwFreeA(order);
            return NBODY_ERROR;
        }

        /* Dark matter is type -1. Baryons and empty slots do not take turns. */
        for (i = 0; i < st->nbody; i++) {
            if (st->bodytab[i].bodynode.type <= -1)
                order[nDark++] = i;
        }

        /* Visit in a new random order each step (Fisher-Yates from the SIDM
         * generator, so the same seed gives the same order). In index order,
         * low-index particles always go first, find more unflagged neighbors,
         * and start more scatters than high-index ones. */
        for (i = nDark - 1; i > 0; i--) {
            int j = (int) mwXrandom(&st->sidmPrng, 0.0, (real) (i + 1));
            int tmp;
            if (j > i)
                j = i;
            tmp = order[i];
            order[i] = order[j];
            order[j] = tmp;
        }

        /* Same time the external force uses, so a bar would be at this step. */
        real barTime = st->step * ctx->timestep - st->previousForwardTime;
        for (i = 0; i < nDark; i++) {
            int b = order[i];
            real prob;
            int found;
            real haloDeltaE;
            mwbool beyondEdge;

            if (scattered[b])
                continue;   /* hit as a partner earlier this step */
            sidmScatterParticle(&st->tree, &st->bodytab[b], ctx, st->sidmJeans, &pq, neighbors, channelProb,
                                &st->sidmPrng, st->bodytab, st->nbody, scattered, barTime,
                                &prob, &found, &haloDeltaE, &beyondEdge);
            st->sidmScatterProb[b] = prob;
            st->sidmNeighborCount[b] = found;
            st->sidmHaloDeltaE[b] = haloDeltaE;
            if (prob > SIDM_LARGE_STEP_PROB)
                nLargeP++;
            if (beyondEdge) {
                nBeyondEdge++;
                rBeyondEdge = mw_fmax(rBeyondEdge, mw_absv(Pos(&st->bodytab[b])));
            }
        }

        /* P = 1 - exp(-S) caps a particle at one scatter per step, so a large
         * share of large probabilities means scatters are being lost. */
        if (!sidmWarnedLargeStep && nDark > 0
            && (real) nLargeP > SIDM_LARGE_STEP_SHARE * (real) nDark) {
            mw_printf("Warning: on SIDM step %u, %.1f%% of dark-matter particles had a scatter "
                      "probability above %.1f. Scatters are undercounted at this time step; "
                      "use a smaller timestep or cross section. (Shown once.)\n",
                      st->step, 100.0 * (real) nLargeP / (real) nDark, SIDM_LARGE_STEP_PROB);
            sidmWarnedLargeStep = TRUE;
        }

        /* Beyond its edge the Jeans grid gives the edge row, whose sigma_r is
         * too high there; sidmJeansRmax sets the edge. */
        if (!sidmWarnedJeansEdge && nBeyondEdge > 0) {
            mw_printf("Warning: on SIDM step %u, %d dark-matter particles were beyond the Jeans grid's "
                      "edge at %g kpc (farthest %.1f kpc). They use the edge value of sigma_r, which is "
                      "too high out there; raise sidmJeansRmax (and rerun "
                      "sidm_figures/jeans_grid_size.py for sidmJeansRows). (Shown once.)\n",
                      st->step, nBeyondEdge, ctx->sidmJeansRmax, rBeyondEdge);
            sidmWarnedJeansEdge = TRUE;
        }

        mwFreeA(pq.neighbors);
        mwFreeA(pq.dists);
        mwFreeA(neighbors);
        mwFreeA(channelProb);
        mwFreeA(order);
    }
    return NBODY_SUCCESS;
}

/* nbMakeTree: initialize tree structure for hierarchical force calculation
 * from body array btab, which contains ctx.nbody bodies.
 */
NBodyStatus nbMakeTree(const NBodyCtx* ctx, NBodyState* st)
{
    NBodyStatus rc;
    NBodyTree* t = &st->tree;

    rc = nbLoadTree(st);
    if (nbStatusIsFatal(rc))
        return rc;

    hackCofM(ctx, &st->tree, t->root, t->rsize);   /* find c-of-m coordinates */

    /* Check if tree structure error occured */
    if (st->tree.structureError)
        return NBODY_TREE_STRUCTURE_ERROR;

    threadTree((NBodyNode*) t->root, NULL);        /* add Next and More links */
    if (ctx->useQuad)                           /* including quad moments? */
        hackQuad(t->root);                      /* assign Quad moments */

    return NBODY_SUCCESS;
}
 

#if 0
/* For testing */
static int luaFindRCrit(lua_State* luaSt)
{
    const NBodyCtx* ctx;
    NBodyCell p;  /* Test cell, just need a set position */
    real rSize, pSize;
    mwvector cmPos = ZERO_VECTOR;

    ctx = checkNBodyCtx(luaSt, 1);
    Pos(&p) = *checkVector(luaSt, 2);
    rSize = luaL_checknumber(luaSt, 3);
    cmPos = *checkVector(luaSt, 4);
    pSize = luaL_checknumber(luaSt, 5);

    lua_pushnumber(luaSt, findRCrit(ctx, &p, rSize, cmPos, pSize));

    return 1;
}

void registerFindRCrit(lua_State* luaSt)
{
    lua_register(luaSt, "findRCrit", luaFindRCrit);
}
#endif

/* SIDM must be real because I'm really dense and my brain scatter probability is high. */