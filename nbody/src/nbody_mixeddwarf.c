/* Copyright (c) 1993, 2001 Joshua E. Barnes, Honolulu, HI.
     Copyright 2010 Matthew Arsenault, Travis Desell, Boleslaw
Szymanski, Heidi Newberg, Carlos Varela, Malik Magdon-Ismail and
Rensselaer Polytechnic Institute.

Copyright (c) 2016-2018 Siddhartha Shelton
This file is part of Milkway@Home.

Milkyway@Home is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

Milkyway@Home is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.    See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with Milkyway@Home.    If not, see <http://www.gnu.org/licenses/>.

The minimum bracketing method is based on results from "Numerical Recipes,
3rd ed." and conforms to the authors' defintion of intellectual
property under their license, and as such does not conflict with
their copyright to their programs which execute similar algorithms.
*/
#include "nbody_priv.h"
#include "milkyway_util.h"
#include "milkyway_math.h"
#include "milkyway_lua.h"
#include "nbody_lua_types.h"
#include "nbody_dwarf_potential.h"
#include "nbody_mass.h"
#include "nbody_mixeddwarf.h"
#include "nbody_types.h"
#include "nbody_potential_types.h"
#include "nbody_io.h"
#include "nbody_math_funcs.h"
#include "nbody_king_model.h"
#ifdef _OPENMP
  #include <omp.h>
#endif

/*Note: minusfivehalves(x) raises to x^-5/2 power and minushalf(x) is x^-1/2*/

 
/*      MODEL SPECIFIC FUNCTIONS       */
static inline real potential( real r, const Dwarf* comp1, const Dwarf* comp2)
{
    /*Be Careful! this function returns the negative of the potential! this is the value of interest, psi*/
    real potential_light  = get_potential(comp1, r);
    real potential_dark   = get_potential(comp2, r);
    real potential_result = (potential_light + potential_dark);

    return (potential_result);
}

static inline real density( real r, const Dwarf* comp1, const Dwarf* comp2)
{
    /*this is the density distribution function. Returns the density at a given radius.*/

    real density_light = get_density(comp1, r);
    real density_dark  = get_density(comp2, r);
    real density_result = (density_light + density_dark );

    return density_result;
}

static inline real max_finder(real (*profile)(real , real , const Dwarf*, const Dwarf*, mwbool), real r, const Dwarf* comp1, const Dwarf* comp2, mwbool isDark, real a, real b, real c, int limit, real tolerance)
{
    /*this is a maxfinding routine to find the maximum of the density.
     * It uses Golden Section Search as outlined in Numerical Recipes 3rd edition
     */
    const real RATIO = 0.61803399;
    const real RATIO_COMPLEMENT = 1.0 - RATIO;
    int counter = 0;

    real x1 = 0.0, x2 = 0.0;
    real x0 = a;
    real x3 = c;

    if (mw_fabs(b - c) > mw_fabs(b - a))
    {
        x1 = b;
        x2 = b + (RATIO_COMPLEMENT * (c - b)); 
    }
    else
    {
        x2 = b;
        x1 = b - (RATIO_COMPLEMENT * (b - a));
    }

    real profile_x1 = -(*profile)(x1, r, comp1, comp2, isDark);
    real profile_x2 = -(*profile)(x2, r, comp1, comp2, isDark);

    while (mw_fabs(x3 - x0) > (tolerance * (mw_fabs(x1) + mw_fabs(x2)) ) )
    {
        counter++;
        if (profile_x2 < profile_x1)
        {
            x0 = x1;
            x1 = x2;
            x2 = RATIO * x2 + RATIO_COMPLEMENT * x3;
            profile_x1 = (real)profile_x2;
            profile_x2 = -(*profile)(x2, r, comp1, comp2, isDark);
        }
        else
        {
            x3 = x2;
            x2 = x1;
            x1 = RATIO * x1 + RATIO_COMPLEMENT * x0;
            profile_x2 = (real)profile_x1;
            profile_x1 = -(*profile)(x1, r, comp1, comp2, isDark);
        }

        if(counter > limit)
        {
            break;
        }
    }

    if (profile_x1 < profile_x2)
    {
        return (-profile_x1);
    }
    else
    {
        return (-profile_x2);
    }
}


static inline real root_finder(real (*func)(real, const Dwarf*, const Dwarf*), const Dwarf* comp1, const Dwarf* comp2, real function_value, real lower_bound, real upper_bound)
{
    //requires lower_bound and upper_bound to evaluate to opposite sign when func-function_value
    unsigned int i = 0;

    int N = 4;
    unsigned int intervals = N;
    real interval_bound = 0.0;

    /*interval + 1 because for N intervals there are N + 1 values*/
    real * values = mwCalloc(intervals + 1, sizeof(real));
    real * interval_bounds = mwCalloc(intervals + 1, sizeof(real));
    /*intervals+1 because you want to include the upperbound in the interval*/
    for(i = 0; i < intervals + 1; i++)
    {
        /* breaking up the range between bounds into smaller intervals*/
        interval_bound = ((upper_bound - lower_bound) * (real)i) / (real)intervals + lower_bound;
        /*function value at those intervals*/
        values[i] = (*func)(interval_bound, comp1, comp2) - function_value;
	if(isnan(values[i]))
	{
		/*If the interval bound is at the singularity, shift it slightly to prevent a nan so that the root can still be found;
		* added specifically to prevent issues with finding the root for an NFW profile*/
		interval_bound += 0.0001;
		values[i] = (*func)(interval_bound, comp1, comp2) - function_value;
	}
	interval_bounds[i] = interval_bound;
    }

    real mid_point = 0;
    real mid_point_funcval = 0;
    unsigned int counter = 0;
    real new_upper_bound = 0;
    real new_lower_bound = 0;
    int roots_found = 0;
    int q = 0;

    /* Find the roots using bisection because it was easy to code and good enough for our purposes
     * this will hop around the different intervals until it checks all of them. This way it does not
     * favor any root.
     */
    for(i = 0; i < intervals; i++)
    {
        q = i;
        if((values[q] > 0 && values[q + 1] < 0) || (values[q] < 0 && values[q + 1] > 0))
        {
            if(values[q] < 0 && values[q + 1] > 0)
            {

                new_lower_bound = interval_bounds[q];
                new_upper_bound = interval_bounds[q + 1];
            }
            else if(values[q] > 0 && values[q + 1] < 0)
            {

                new_lower_bound = interval_bounds[q + 1];
                new_upper_bound = interval_bounds[q];
            }
            else
            {
                continue;
            }

            mid_point_funcval = 1;
            counter = 0;
            while(mw_fabs(mid_point_funcval) > .0001)
            {
                mid_point = (new_lower_bound + new_upper_bound) / 2.0;
                mid_point_funcval = (*func)(mid_point, comp1, comp2) - function_value;

                if(mid_point_funcval < 0.0)
                {
                    new_lower_bound = mid_point;
                }
                else
                {
                    new_upper_bound = mid_point;
                }
                counter++;

                if(counter > 10000)
                {
                    break;
                }
            }

            /* If it found a sign change, then the root finder definitly got close. So it will always say it found one. */
            roots_found++;

        }

        if(roots_found != 0)
        {
            break;
        }
    }

    if(roots_found == 0)
    {
        mid_point = 0.0;
    }

    free(values);
    free(interval_bounds);

    return mid_point;
}

/*      VELOCITY DISTRIBUTION FUNCTION CALCULATION      */
static real fun(real ri, const Dwarf* comp1, const Dwarf* comp2, real energy, mwbool isDark)
{
    real first_deriv_density = 0.0;
    real second_deriv_density = 0.0;
    real denominator = 0.0; /*the demoninator of the distribution function: 1/sqrt(E-Psi)*/

    /* Both derivatives of a function probe the same five radii, and the
     * potential at ri (denominator) is one of them: evaluate each probe
     * once (15 profile evaluations instead of 29-32) and combine with the
     * unchanged stencil formulas. Bit-identical: pure functions, same
     * arguments (see derivative_stencil). */
    real pot1[5], pot2[5], den[5];
    const int centered = derivative_stencil(get_potential, ri, comp1, pot1);
    (void) derivative_stencil(get_potential, ri, comp2, pot2);

    // Potential derivatives must be calculated with both components combined since the velocity is dependent on the total potential of the dwarf
    real first_deriv_psi  = first_derivative_from(pot1, centered) + first_derivative_from(pot2, centered);

    real second_deriv_psi = second_derivative_from(pot1, centered) + second_derivative_from(pot2, centered);

    // Density derivatives must be calculated for each component so that baryons are not assigned dark matter velocities and vice versa
    (void) derivative_stencil(get_density, ri, isDark ? comp2 : comp1, den);
    first_deriv_density  = first_derivative_from(den, centered);
    second_deriv_density = second_derivative_from(den, centered);

    /* potential(ri, comp1, comp2) = get_potential(comp1, ri) + get_potential(comp2, ri):
     * the probe at x itself (centered f[2], forward f[0]) */
    const int at_ri = centered ? 2 : 0;
    const real potential_ri = pot1[at_ri] + pot2[at_ri];

    /*
    * Instead of calculating the second derivative of density with respect to -pot directly,
    * did product rule since both density and pot are functions of radius.
    */

    /*
     * we take the absolute value in the squareroot even though we shouldn't. We do this because there is a singularity in the
     * denom. After this occurs, the numbers in the squareroot become negative or: E-psi = neg because psi > E after the singularity.
     * we took the absolute value to avoid NANs from this. It is ok to do this because the alternative would be stopping the procedure
     * just before it goes to the singlularity. Either way, we over estimate or under estimate the denom by the same amount (the step size)
     */


    /*just in case*/
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfloat-equal"
    if(first_deriv_psi == 0.0)
    {
#pragma GCC diagnostic pop
        first_deriv_psi = 1.0e-6;//this should be small enough
    }

    /*second derivative of density with respect to -potential (psi) */
    real dsqden_dpsisq = second_deriv_density * inv(first_deriv_psi) - first_deriv_density * second_deriv_psi * inv(sqr(first_deriv_psi));
    real diff = mw_fabs(energy - potential_ri);

    /*we don't want to have a 0 in the demon*/
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfloat-equal"
    if(diff != 0.0)
    {
#pragma GCC diagnostic pop
        denominator = minushalf( diff );
    }
    else
    {
        /*if the r is exactly at the singularity then move it a small amount.*/
        denominator = minushalf( mw_fabs(energy - potential(ri + 0.0001, comp1, comp2) ) );
    }


    /*
     * the second derivative term should be divided by the first derivate of psi.
     * However, from changing from dpsi to dr we multiply by first derivative of psi.
     * Since these undo each other we left them out completely.
     */

    real func = dsqden_dpsisq * denominator;
    //printf("radius: %1f, energy: %1f, numerator: %1f, denom: %1f, func: %1f\n", ri, energy, dsqden_dpsisq, 1.0 / denominator, func);

    return func;

}

static inline real find_upperlimit_r(const Dwarf* comp1, const Dwarf* comp2, real energy, real search_range, real r)
{
    int counter = 0;
    real upperlimit_r = 0.0;

    do
    {
        upperlimit_r = root_finder(potential, comp1, comp2, energy, 0.0, search_range);

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfloat-equal"
        if(isinf(upperlimit_r) == FALSE && upperlimit_r != 0.0 && isnan(upperlimit_r) == FALSE){break;}
#pragma GCC diagnostic pop

        counter++;

        if(counter > 100)
        {
            upperlimit_r = r;
            break;
        }

    }while(1);

    return mw_fabs(upperlimit_r);
}

/* dist_fun's integration limits for a given energy (non-King models),
 * split out so dist_fun and the batched path (dist_fun_batch) share the
 * exact same arithmetic. */
static void dist_fun_limits(real energy, real r, const Dwarf* comp1, const Dwarf* comp2,
                            real* lowerOut, real* upperOut)
{
    real mass_l   = comp1->mass; /*mass of the light component*/
    real mass_d   = comp2->mass; /*mass of the dark component*/
    real rscale_l = comp1->scaleLength; /*scale radius of the light component*/
    real rscale_d = comp2->scaleLength; /*scale radius of the dark component*/
    real upperlimit_r = 0.0;
    real lowerlimit_r = 0.0;
    int counter = 0;
    real search_range = 0.0;

    /*this starting point is 20 times where the dark matter component is equal to the energy, since the dark matter dominates unless there is no dark matter component*/
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfloat-equal"
    if (mass_d == 0) {
#pragma GCC diagnostic pop
        search_range = 20.0 * mw_sqrt( mw_fabs( sqr(mass_l / energy) - sqr(rscale_l) ));
    } else {
        search_range = 20.0 * mw_sqrt( mw_fabs( sqr(mass_d / energy) - sqr(rscale_d) ));
    }

    /*dynamic search range*/
    /* This is done this way because we are searching for the r' where:
     * psi(r') = energy = psi(r) - .5 v^2
     * since psi is a positive quantity, the right hand side is always less than/equal to psi(r),
     * this corresponds to larger r (smaller psi). Therefore,
     * as long as the psi(r') > energy we continue to expand the search range
     * in order to have that energy inside the search range,
     * we want to be able to find a root within the search range, so we make sure that the range includes the root.
     * By this, we mean that we want to find a root within a range (r1, r2), where
     * psi(r1) > energy and psi(r2) < energy
     */

    {
        while(potential(search_range, comp1, comp2) > energy)
        {
            search_range = 100.0 * search_range;
            if(counter > 100)
            {
                search_range = 100.0 * (rscale_l + rscale_d);//default
                break;
            }
            counter++;
        }
        upperlimit_r = find_upperlimit_r(comp1, comp2, energy, search_range, r);
        /* This lowerlimit should be good enough. In the important case where the upperlimit is small (close to the singularity in the integrand)
        * then 5 times it is already where the integrand is close to 0 since it goes to 0 quickly.
        */
        lowerlimit_r = 10.0 * (upperlimit_r);
    }
    *lowerOut = lowerlimit_r;
    *upperOut = upperlimit_r;
}

static real dist_fun(real v, real r, const Dwarf* comp1, const Dwarf* comp2, mwbool isDark)
{
    /*This returns the value of the distribution function*/

    real distribution_function = 0.0;
//     real cons = inv( (mw_sqrt(8.0) * sqr(M_PI)) );
    const real cons = 0.03582244801567226;
    real energy = 0.0;
    real upperlimit_r = 0.0;
    real lowerlimit_r = 0.0;

    /*energy as defined in binney*/
    energy = potential(r, comp1, comp2) - 0.5 * v * v;

    if (comp1->type != King && comp2->type != King) {
        dist_fun_limits(energy, r, comp1, comp2, &lowerlimit_r, &upperlimit_r);
        /*This calls guassian quad to integrate the function for a given energy*/
        distribution_function = v * v * cons * gauss_quad(fun, lowerlimit_r, upperlimit_r, comp1, comp2, energy, isDark);
    } else {
        real king_energy, rho1, sig;
        if (comp1->type == King && comp1->mass > 0.0) {
            king_energy = energy + comp1->phi0; // phi0 in definition of relative energy is nonzero for king profile
            rho1 = comp1->rho1;
            sig = comp1->sigma;
        } else if (comp2->type == King && comp2->mass > 0.0) {
            king_energy = energy + comp2->phi0;
            rho1 = comp2->rho1;
            sig = comp2->sigma;
        }
        
        real king_df = rho1*minusthreehalves(2 * M_PI * sig * sig)*(mw_exp(king_energy/(sig * sig)) - 1.0);

        distribution_function = v * v * king_df;
    }
    return distribution_function;
}

/* ===== Phase-1 batching =====
 *
 * Each body needs ~14 dist_fun integrals: ~13 from the golden-section
 * max_finder and ~1.5 from the rejection loop. They run one after the
 * other, and each is small (~330 integrand nodes):
 * Batching gives both a few large units of work per body instead.
 *
 *  - Golden section: each iteration's next probe is one of two points
 *    that are known BEFORE the comparison that picks between them, so
 *    the probes of the next few iterations (both branches) can be
 *    evaluated in one batch. Better still, the path is predicted from
 *    the previous body with a similar r (p1Pred), so a batch holds the
 *    predicted path plus each level's other branch: usually the whole
 *    search in one call. The search itself then runs exactly as
 *    max_finder does, reading values from a cache.
 *  - Rejection loop: candidate velocities depend only on the PRNG, not
 *    on dist_max, so a copy of the PRNG state predicts the next few
 *    candidates. They are evaluated speculatively (in the first
 *    golden-section batch); the real loop then draws from the real
 *    state, so the PRNG sequence is untouched.
 * dist_fun is a pure function of (v, r), so a cached value is exactly
 * what a direct call would return. */

static const real P1_DF_CONS = 0.03582244801567226;   /* dist_fun's cons */

/* Batching mode. */
enum { P1_BATCH_OFF = 0, P1_BATCH_CPU = 1 };

/* Batching mode for this model pair (King has no dist_fun_limits path). */
static int p1BatchMode(const Dwarf* comp1, const Dwarf* comp2)
{
    if (comp1->type == King || comp2->type == King)
        return P1_BATCH_OFF;
#ifdef _OPENMP
    {
        static int cpuBatch = -1;
        if (cpuBatch < 0)
        {
            const char* e = getenv("NBODY_P1_CPU_BATCH");
            cpuBatch = e ? atoi(e) : 1;
        }
        /* one thread: speculation would only add work */
        if (cpuBatch && omp_get_max_threads() > 1)
            return P1_BATCH_CPU;
    }
#endif
    return P1_BATCH_OFF;
}

/* Speculation shape
 *   NBODY_P1_SPEC_DEPTH0    full-tree depth of the first batch when no
 *                           path prediction exists yet
 *   NBODY_P1_SPEC_DEPTH     full-tree depth after a misprediction
 *   NBODY_P1_SPEC_CAND      rejection candidates per batch
 *   NBODY_P1_SPEC_SIBLINGS  0: predicted path only, 1: also each
 *                           level's other branch
 *   NBODY_P1_PREDICT=0      disable path prediction (always full trees)
 *   NBODY_P1_CPU_BATCH=0    CPU: no batching (per-integral OpenMP) */
static int p1SpecMode = -1;
static int p1SpecDepth0 = -1;
static int p1SpecDepth = -1;
static int p1SpecCand  = -1;
static int p1SpecSiblings = -1;

static int p1EnvInt(const char* name, int def, int lo, int hi)
{
    const char* e = getenv(name);
    int v = e ? atoi(e) : def;
    return v < lo ? lo : (v > hi ? hi : v);
}

static void p1SpecInit(int mode)
{
    if (p1SpecMode == mode) return;
    p1SpecMode = mode;
    p1SpecDepth0   = p1EnvInt("NBODY_P1_SPEC_DEPTH0",   2, 0, 8);
    p1SpecDepth    = p1EnvInt("NBODY_P1_SPEC_DEPTH",    2, 1, 8);
    p1SpecCand     = p1EnvInt("NBODY_P1_SPEC_CAND",     2, 1, 64);
    p1SpecSiblings = p1EnvInt("NBODY_P1_SPEC_SIBLINGS", 0, 0, 1);
}

/* out[j] = dist_fun(vs[j], r, ...). Non-King models only. */
static void dist_fun_batch(const real* vs, int m, real r, const Dwarf* comp1, const Dwarf* comp2,
                           mwbool isDark, real* out)
{
    real* en    = (real*) mwMalloc((size_t) m * 3 * sizeof(real));
    real* lo    = en + m;
    real* hi    = en + 2 * m;
    real** nx   = (real**) mwMalloc((size_t) m * sizeof(real*));
    int* nIter  = (int*) mwMalloc((size_t) m * sizeof(int));
    int* off    = (int*) mwMalloc((size_t) (m + 1) * sizeof(int));
    int j;

    /* setup per integral (root finding etc.); independent and pure */
  #pragma omp parallel for schedule(dynamic, 1)
    for (j = 0; j < m; ++j)
    {
        en[j] = potential(r, comp1, comp2) - 0.5 * vs[j] * vs[j];
        dist_fun_limits(en[j], r, comp1, comp2, &lo[j], &hi[j]);
        nIter[j] = 0;
        nx[j] = gauss_quad_nodes(lo[j], hi[j], &nIter[j]);
        if (!nx[j]) nIter[j] = 0;
    }

    off[0] = 0;
    for (j = 0; j < m; ++j)
        off[j + 1] = off[j] + 3 * nIter[j];
    const int total = off[m];

    double* xs = (double*) mwMalloc((size_t) (total > 0 ? total : 1) * 3 * sizeof(double));
    double* es = xs + total;
    double* fv = xs + 2 * total;
    for (j = 0; j < m; ++j)
    {
        for (int gi = 0; gi < 3 * nIter[j]; ++gi)
        {
            xs[off[j] + gi] = nx[j][4*(gi/3) + (gi%3)];
            es[off[j] + gi] = en[j];
        }
    }

    int gi;
  #pragma omp parallel for schedule(static)
    for (gi = 0; gi < total; ++gi)
        fv[gi] = fun(xs[gi], comp1, comp2, es[gi], isDark);

    for (j = 0; j < m; ++j)
    {
        /* gauss_quad returns 0.0 when its node buffer can't be allocated */
        real gq = nx[j] ? gauss_quad_sum(nx[j], nIter[j], fv + off[j], lo[j], hi[j]) : 0.0;
        out[j] = vs[j] * vs[j] * P1_DF_CONS * gq;
        free(nx[j]);
    }

    free(xs);
    free(off);
    free(nIter);
    free(nx);
    free(en);
}

/* dist_fun values for the current r, keyed by the exact bits of v */
typedef struct
{
    real* v;
    real* d;
    int n, cap;
} P1Cache;

static int p1CacheFind(const P1Cache* c, real v, real* d)
{
    for (int i = c->n - 1; i >= 0; --i)
    {
        if (memcmp(&c->v[i], &v, sizeof(real)) == 0)
        {
            *d = c->d[i];
            return 1;
        }
    }
    return 0;
}

/* Evaluate the not-yet-cached entries of vs[0..m) in one batch. */
static void p1CacheFill(P1Cache* c, const real* vs, int m, real r,
                        const Dwarf* comp1, const Dwarf* comp2, mwbool isDark)
{
    real* todo = (real*) mwMalloc((size_t) m * 2 * sizeof(real));
    real* res = todo + m;
    int k = 0;
    for (int i = 0; i < m; ++i)
    {
        real d;
        int dup = p1CacheFind(c, vs[i], &d);
        for (int t = 0; t < k && !dup; ++t)
            dup = (memcmp(&todo[t], &vs[i], sizeof(real)) == 0);
        if (!dup)
            todo[k++] = vs[i];
    }
    if (k > 0)
    {
        dist_fun_batch(todo, k, r, comp1, comp2, isDark, res);
        if (c->n + k > c->cap)
        {
            c->cap = 2 * (c->n + k) + 64;
            c->v = (real*) mwRealloc(c->v, (size_t) c->cap * sizeof(real));
            c->d = (real*) mwRealloc(c->d, (size_t) c->cap * sizeof(real));
        }
        for (int i = 0; i < k; ++i)
        {
            c->v[c->n] = todo[i];
            c->d[c->n] = res[i];
            ++c->n;
        }
    }
    free(todo);
}

static real p1CacheGet(P1Cache* c, real v, real r, const Dwarf* comp1, const Dwarf* comp2, mwbool isDark)
{
    real d;
    if (p1CacheFind(c, v, &d))
        return d;
    p1CacheFill(c, &v, 1, r, comp1, comp2, isDark);
    if (p1CacheFind(c, v, &d))
        return d;
    return dist_fun(v, r, comp1, comp2, isDark);   /* not reached */
}

/* Growable list of speculative probe velocities. */
typedef struct
{
    real* v;
    int n, cap;
} P1List;

static void p1ListPush(P1List* l, real v)
{
    if (l->n == l->cap)
    {
        l->cap = 2 * l->cap + 32;
        l->v = (real*) mwRealloc(l->v, (size_t) l->cap * sizeof(real));
    }
    l->v[l->n++] = v;
}

/* Golden-section state, stepped with max_finder's exact expressions. */
typedef struct
{
    real x0, x1, x2, x3;
    int counter;
} P1Golden;

static const real P1_RATIO = 0.61803399;
static const real P1_RATIO_COMPLEMENT = 1.0 - 0.61803399;

static int p1GoldenContinue(const P1Golden* s, real tolerance)
{
    return mw_fabs(s->x3 - s->x0) > (tolerance * (mw_fabs(s->x1) + mw_fabs(s->x2)));
}

/* branch taken when profile_x2 < profile_x1; next probe is x2 */
static void p1GoldenStepA(P1Golden* s)
{
    s->x0 = s->x1;
    s->x1 = s->x2;
    s->x2 = P1_RATIO * s->x2 + P1_RATIO_COMPLEMENT * s->x3;
}

/* the other branch; next probe is x1 */
static void p1GoldenStepB(P1Golden* s)
{
    s->x3 = s->x2;
    s->x2 = s->x1;
    s->x1 = P1_RATIO * s->x1 + P1_RATIO_COMPLEMENT * s->x0;
}

/* Push the probes of the next `depth` iterations from state s, both
 * branches, pruned where the loop would stop. */
static void p1GoldenSpeculate(P1Golden s, int depth, int limit, real tolerance, P1List* out)
{
    if (depth <= 0 || s.counter > limit || !p1GoldenContinue(&s, tolerance))
        return;
    P1Golden a = s, b = s;
    a.counter = b.counter = s.counter + 1;
    p1GoldenStepA(&a);
    p1ListPush(out, a.x2);
    p1GoldenSpeculate(a, depth - 1, limit, tolerance, out);
    p1GoldenStepB(&b);
    p1ListPush(out, b.x1);
    p1GoldenSpeculate(b, depth - 1, limit, tolerance, out);
}

/* Golden-section path prediction. The whole search is a deterministic
 * function of (r, isDark), and bodies with nearby r take nearly the same
 * branches; they differ only where two probes are close to a tie. The
 * branch bits of the last search in each log(r) bucket predict the next
 * one. This only chooses WHICH points get evaluated speculatively; every
 * value the search uses is a real dist_fun evaluation. */
#define P1_PRED_BUCKETS 4096
typedef struct
{
    unsigned short bits;   /* bit i: iteration i+1 took the "A" branch */
    unsigned char len;     /* iterations recorded, 0 = empty */
} P1Pred;
static P1Pred p1Pred[2][P1_PRED_BUCKETS];
static int p1PredictOn = -1;

static int p1PredBucket(real r)
{
    double l = log((double) r);
    if (!(l > -12.0)) return 0;   /* also catches NaN */
    int b = (int) ((l + 12.0) * (P1_PRED_BUCKETS / 18.0));
    return b < P1_PRED_BUCKETS ? b : P1_PRED_BUCKETS - 1;
}

static const P1Pred* p1PredLookup(real r, mwbool isDark)
{
    const P1Pred* t = p1Pred[isDark ? 1 : 0];
    const int b = p1PredBucket(r);
    for (int d = 0; d < 16; ++d)
    {
        if (b - d >= 0 && t[b - d].len) return &t[b - d];
        if (b + d < P1_PRED_BUCKETS && t[b + d].len) return &t[b + d];
    }
    return NULL;
}

/* Push the probes along the predicted path plus (p1SpecSiblings), at
 * every level, the probe of the other branch, so one misprediction still
 * finds its point in the cache. 2 points per iteration instead of
 * 2^depth; 1 without siblings. */
static void p1GoldenSpeculatePath(P1Golden s, const P1Pred* pred, int limit, real tolerance, P1List* out)
{
    while (s.counter <= limit && p1GoldenContinue(&s, tolerance))
    {
        const int i = s.counter;   /* iteration about to run, 0-based */
        P1Golden a = s, b = s;
        a.counter = b.counter = s.counter + 1;
        p1GoldenStepA(&a);
        p1GoldenStepB(&b);
        const int takeA = (i < pred->len) && ((pred->bits >> i) & 1);
        if (p1SpecSiblings || i >= pred->len)
        {
            p1ListPush(out, a.x2);
            p1ListPush(out, b.x1);
        }
        else
        {
            p1ListPush(out, takeA ? a.x2 : b.x1);
        }
        if (i >= pred->len)
            break;
        s = takeA ? a : b;
    }
}

/* max_finder(dist_fun, r, ..., a, b, c, limit, tolerance), same result,
 * with speculative batched evaluation. `extra` (rejection candidates)
 * rides along in the first batch. */
static real p1MaxFinderDist(P1Cache* cache, real r, const Dwarf* comp1, const Dwarf* comp2, mwbool isDark,
                            real a, real b, real c, int limit, real tolerance,
                            const real* extra, int nExtra)
{
    P1Golden s;
    P1List spec = { NULL, 0, 0 };
    s.counter = 0;
    s.x0 = a;
    s.x3 = c;
    if (mw_fabs(b - c) > mw_fabs(b - a))
    {
        s.x1 = b;
        s.x2 = b + (P1_RATIO_COMPLEMENT * (c - b));
    }
    else
    {
        s.x2 = b;
        s.x1 = b - (P1_RATIO_COMPLEMENT * (b - a));
    }

    if (p1PredictOn < 0)
    {
        const char* e = getenv("NBODY_P1_PREDICT");
        p1PredictOn = e ? atoi(e) : 1;
    }
    const P1Pred* pred = p1PredictOn ? p1PredLookup(r, isDark) : NULL;
    unsigned int bits = 0;

    p1ListPush(&spec, s.x1);
    p1ListPush(&spec, s.x2);
    if (pred)
        p1GoldenSpeculatePath(s, pred, limit, tolerance, &spec);
    else
        p1GoldenSpeculate(s, p1SpecDepth0, limit, tolerance, &spec);
    for (int i = 0; i < nExtra; ++i)
        p1ListPush(&spec, extra[i]);
    p1CacheFill(cache, spec.v, spec.n, r, comp1, comp2, isDark);

    real profile_x1 = -p1CacheGet(cache, s.x1, r, comp1, comp2, isDark);
    real profile_x2 = -p1CacheGet(cache, s.x2, r, comp1, comp2, isDark);

    while (p1GoldenContinue(&s, tolerance))
    {
        s.counter++;
        const int takeA = (profile_x2 < profile_x1);
        if (takeA && s.counter <= 16)
            bits |= 1u << (s.counter - 1);
        real probe, d;
        if (takeA)
        {
            p1GoldenStepA(&s);
            profile_x1 = profile_x2;
            probe = s.x2;
        }
        else
        {
            p1GoldenStepB(&s);
            profile_x2 = profile_x1;
            probe = s.x1;
        }
        if (!p1CacheFind(cache, probe, &d))
        {
            /* past the speculated tree: this probe plus the next levels */
            spec.n = 0;
            p1ListPush(&spec, probe);
            p1GoldenSpeculate(s, p1SpecDepth - 1, limit, tolerance, &spec);
            p1CacheFill(cache, spec.v, spec.n, r, comp1, comp2, isDark);
            d = p1CacheGet(cache, probe, r, comp1, comp2, isDark);
        }
        if (takeA)
            profile_x2 = -d;
        else
            profile_x1 = -d;

        if (s.counter > limit)
            break;
    }
    free(spec.v);

    {
        P1Pred* slot = &p1Pred[isDark ? 1 : 0][p1PredBucket(r)];
        slot->bits = (unsigned short) bits;
        slot->len = (unsigned char) (s.counter < 16 ? s.counter : 16);
    }

    if (profile_x1 < profile_x2)
        return (-profile_x1);
    else
        return (-profile_x2);
}

/*      SAMPLING FUNCTIONS      */
static inline real r_mag(dsfmt_t* dsfmtState, const Dwarf* comp, real rho_max, real bound)
{
    int counter = 0;
    real r = 0.0, u = 0.0, val = 0.0;

    /*this technically calls the massless density but that is fine because
    * the masses would cancel in the denom since
    * we are sampling the one component model.
    */

    /* the sampling is protected from r = 0. if profiles have a singularity there they would return inf or NANs
     * this would not satisfy the break conidition so it would choose another r.
     * if counter limit is reached r = 0 is returned which isn't accepted in the calling function so sampling is redone.
     */
    while (1)
    {
        r = (real)mwXrandom(dsfmtState, 0.0, 1.0) * bound;
        u = (real)mwXrandom(dsfmtState, 0.0, 1.0);
        val = r * r * get_density(comp, r);
        if(val / rho_max > u)
        {
            break;
        }

        if(counter > 1000)
        {
            r = 0;
            break;
        }
        else
        {
            counter++;
        }
    }
    return r;
}

static inline real vel_mag(real r, const Dwarf* comp1, const Dwarf* comp2, mwbool isDark ,dsfmt_t* dsfmtState)
{

    /*
     * WE TOOK IN MASS IN SIMULATION UNITS, WHICH HAVE THE UNITS OF KPC^3/GY^2
     * LENGTH IN KPC AND TIME IN GY THEREFORE, THE velocities ARE OUTPUTING IN KPC/GY
     * THIS IS EQUAL TO 0.977813107 KM/S
     */


    int counter = 0;
    real v = 0.0, u = 0.0, d = 0.0;

    /* having the upper limit as exactly v_esc is bad since the dist fun seems to blow up there for small r. */
    real v_esc = 0.0;
    real potential_offset = 0.0; // phi_0 in the definition for relative energy
    
    // This logic is okay since King model is 1 component for now (only 1 comp mass is nonzero)
    if (comp1->type == King && comp1->mass > 0.0) {
        potential_offset = -(comp1->mass)/(comp1->r_t);
    } else if (comp2->type == King && comp2->mass > 0.0) {
        potential_offset = -(comp2->mass)/(comp2->r_t);
    }
    v_esc = 0.99 * mw_sqrt( mw_fabs(2.0 * (potential( r, comp1, comp2) + potential_offset)) );

    const int batchMode = p1BatchMode(comp1, comp2);
    if (batchMode != P1_BATCH_OFF)
    {
        /* Same samples as the loop below, batched (see "Phase-1
         * batching" above). */
        p1SpecInit(batchMode);
        P1Cache cache = { NULL, NULL, 0, 0 };
        real* cand = (real*) mwMalloc((size_t) p1SpecCand * sizeof(real));
        dsfmt_t* peek = (dsfmt_t*) mwMallocA(sizeof(dsfmt_t));
        int k;

        /* the first p1SpecCand rejection candidates, from a PRNG copy */
        *peek = *dsfmtState;
        for (k = 0; k < p1SpecCand; ++k)
        {
            cand[k] = (real)mwXrandom(peek, 0.0, 1.0) * v_esc;
            (void) mwXrandom(peek, 0.0, 1.0);
        }

        real dist_max = p1MaxFinderDist(&cache, r, comp1, comp2, isDark, 0.0, 0.5 * v_esc, v_esc, 10, 1.0e-2,
                                         cand, p1SpecCand);
        while(1)
        {
            v = (real)mwXrandom(dsfmtState, 0.0, 1.0) * v_esc;
            u = (real)mwXrandom(dsfmtState, 0.0, 1.0);
            if (!p1CacheFind(&cache, v, &d))
            {
                /* out of predicted candidates: this one plus the next few */
                cand[0] = v;
                *peek = *dsfmtState;
                for (k = 1; k < p1SpecCand; ++k)
                {
                    cand[k] = (real)mwXrandom(peek, 0.0, 1.0) * v_esc;
                    (void) mwXrandom(peek, 0.0, 1.0);
                }
                p1CacheFill(&cache, cand, p1SpecCand, r, comp1, comp2, isDark);
                d = p1CacheGet(&cache, v, r, comp1, comp2, isDark);
            }

            if(mw_fabs(d / dist_max) > u)
            {
                break;
            }

            if(counter > 1000)
            {
                v = 0;
                break;
            }
            else
            {
                counter++;
            }
        }
        mwFreeA(peek);
        free(cand);
        free(cache.v);
        free(cache.d);
        return v;
    }

    real dist_max = max_finder(dist_fun, r, comp1, comp2, isDark, 0.0, 0.5 * v_esc, v_esc, 10, 1.0e-2);
    while(1)
    {
        v = (real)mwXrandom(dsfmtState, 0.0, 1.0) * v_esc;
        u = (real)mwXrandom(dsfmtState, 0.0, 1.0);
        d = dist_fun(v, r, comp1, comp2, isDark);

        if(mw_fabs(d / dist_max) > u)
        {
            break;
        }

        if(counter > 1000)
        {
            v = 0;
            break;
        }
        else
        {
            counter++;
        }
    }

    return v; //kpc/Gyr
}

static inline mwvector get_components(dsfmt_t* dsfmtState, real rad)
{
    /* assigns angles. Allows for non-circular orbits.*/
    /* have to sample in this way because sampling angles and then converting
     * to xyz leads to strong dependence on the rad, which could lead to bunching
     * at the poles.
     */
    real r_sq = 0.0, r_scaling = 0.0;
    mwvector vec = ZERO_VECTOR;

    do
    {
        vec = mwRandomUnitPoint(dsfmtState); /* pick point in NDIM-space */
        r_sq = mw_sqrv(vec);                 /* compute radius squared */
    }
    while (r_sq > 1.0);                      /* reject if outside unit sphere */

    r_scaling = rad / mw_sqrt(r_sq);         /* compute scaling factor */
    mw_incmulvs(vec, r_scaling);             /* rescale to radius given */

    /* this is r * (u_vec / |u|).
     * the r gives the magnitude, rad.
     * u_vec, which is the unit point original picked, vec,
     * divided by the magnitude |u|, which is sqrt(r_sq),
     * gives it a direction (unit vector).
     */
    return vec;
}

static int cm_correction_by_comp(real * x, real * y, real * z, real * vx, real * vy, real * vz, real * mass,
                                                                mwvector rShift, mwvector vShift, real comp_mass, unsigned int compStart, unsigned int compEnd)
{
    /*
     * This function takes the table of bodies produced and zeroes the center of mass
     * and center of momentum. It then shifts the center of mass and center of momentum
     * to the expected value for its position in the orbit.
     */
    real cm_x = 0.0;
    real cm_y = 0.0;
    real cm_z = 0.0;
    real cm_vx = 0.0;
    real cm_vy = 0.0;
    real cm_vz = 0.0;
    unsigned int i = 0;
    for(i = compStart; i < compEnd; i++)
    {
        cm_x += mass[i] * x[i];
        cm_y += mass[i] * y[i];
        cm_z += mass[i] * z[i];

        cm_vx += mass[i] * vx[i];
        cm_vy += mass[i] * vy[i];
        cm_vz += mass[i] * vz[i];
    }

    cm_x = cm_x / (comp_mass);
    cm_y = cm_y / (comp_mass);
    cm_z = cm_z / (comp_mass);

    cm_vx = cm_vx / (comp_mass);
    cm_vy = cm_vy / (comp_mass);
    cm_vz = cm_vz / (comp_mass);

    for(i = compStart; i < compEnd; i++)
    {
        x[i] = x[i] - cm_x + rShift.x;
        y[i] = y[i] - cm_y + rShift.y;
        z[i] = z[i] - cm_z + rShift.z;

        vx[i] = vx[i] - cm_vx + vShift.x;
        vy[i] = vy[i] - cm_vy + vShift.y;
        vz[i] = vz[i] - cm_vz + vShift.z;
    }
    return 1;
}

void set_model_params(Dwarf* comp)
{
    /*If a model needs to compute secondary parameters based off the user inputted ones (usually mass and rscale),
    then this function computes those and updates the associated Dwarf struct with those values.*/

    switch(comp->type) {
        case NFW:
        case Cored:
        {
            /* ps is the NFW characteristic density (Navarro et al. 1997 / Binney p0).
             * p0 is only the cored isothermal central density. */
            real mass = comp->mass; 
            real rscale = comp->scaleLength;
            real r200 = mw_cbrt(mass / (vol_pcrit));//vol_pcrit = 200.0 * pcrit * PI_4_3
            real c = r200 / rscale; //halo concentration
            real term = mw_log(1.0 + c) - c / (1.0 + c);
            real ps = 200.0 * cube(c) * pcrit / (3.0 * term); //NFW characteristic density
            real p0 = 0.0; //cored isothermal central density
            real rcut = comp->rcut;
            real rdecay = 0.0;
            real pcut = 0.0;
            real delta = 0.0;
            real m_nfw_cut = 0.0;
            real const_gamma_func = 0.0;
            real psi_nfw_cut = 0.0;
            real psi_cut_cut = 0.0; 
            real mcut_pref = 0.0;
            real m_nfw_r1 = 0.0;
            real m_iso_r1 = 0.0;
            real psi_nfw_r1 = 0.0;
            real psi_iso_r1 = 0.0;

            if (rcut != 0.0) {
                rdecay = 0.3 * rcut;
                pcut = ps * inv(rcut / rscale) * inv(sqr(1.0 + rcut / rscale));
                delta = (rcut / rdecay) - (1.0 + 3.0 * (rcut / rscale)) / (1.0 + (rcut / rscale));
                m_nfw_cut = 4.0 * M_PI * ps * cube(rscale) * (mw_log((rscale + rcut) / rscale) - rcut / (rscale + rcut));
                const_gamma_func = UpperIncompleteGammaFunc(delta + 3, rcut / rdecay);
                psi_nfw_cut = 4.0 * M_PI * ps * cube(rscale) * mw_log(1.0 + rcut / rscale) * inv(rcut);
                mcut_pref = 4.0 * M_PI * pcut * mw_pow(rcut, -delta) * mw_exp(rcut / rdecay) * mw_pow(rdecay, delta + 3);
                psi_cut_cut = mcut_pref * (UpperIncompleteGammaFunc(delta + 2, rcut / rdecay) * inv(rdecay));
            }
            if(comp->type == Cored)
            {       
                real r1 = comp->r1;
                real rc = comp->rc;

                real p0_ps = (rscale + rscale * sqr(r1 / rc)) / (r1 * sqr(1.0 + r1 / rscale)); //Ratio of p0 to ps

                p0 = ps * p0_ps; //central density of the isothermal inner profile

                m_nfw_r1 = 4.0 * M_PI * ps * cube(rscale) * (mw_log((rscale + r1) / rscale) - r1 / (rscale + r1));
                m_iso_r1 = 4.0 * M_PI * p0 * sqr(rc) * (r1 - rc * mw_atan(r1 / rc));
                psi_nfw_r1 = 4.0 * M_PI * ps * cube(rscale) * mw_log(1.0 + r1 / rscale) * inv(r1);
                psi_iso_r1 = -4.0 * M_PI * p0 * sqr(rc) * (mw_log(sqr(rc) + sqr(r1)) / 2.0 + rc * mw_atan(r1 / rc) / r1);

            }

            comp->r200 = r200;
            comp->p0 = p0;
            comp->ps = ps;
            comp->rdecay = rdecay;
            comp->pcut = pcut;
            comp->delta = delta;
            comp->m_nfw_cut = m_nfw_cut;
            comp->const_gamma_func = const_gamma_func;
            comp->psi_nfw_cut = psi_nfw_cut;
            comp->psi_cut_cut = psi_cut_cut;
            comp->mcut_pref = mcut_pref;
            comp->m_nfw_r1 = m_nfw_r1;
            comp->m_iso_r1 = m_iso_r1;
            comp->psi_nfw_r1 = psi_nfw_r1;
            comp->psi_iso_r1 = psi_iso_r1;
            break;
        }
        case King:
        {
            /*NOTE: This uses mw_erf which needs further testing to determine whether there are differences between different OS.*/
            // (For king model only) For a given W0, M, r_t: calculates r0, mu, rho0, sigma, rho1, phi0.
            // Runs ODE2ndOrderSolver to find tidal to King radius ratio, gauss_quad to integrate dimensionless mass.
            real M = comp->mass;
            real W0 = comp->W0;
            real r_t = comp->scaleLength;

            real Rt = ODE2ndOrderSolver(10000, 1000, W0, 0.0, kingDimless2ndDeriv, comp, 1);
            real mu = gauss_quad(kingDimlessMass, 0.00001, Rt, comp, comp, 0.0, FALSE);

            real r0 = r_t/Rt;
            real rho0 = M/(r0*r0*r0*mu);
            
            // save these values into the Dwarf struct
            comp->phi0 = -M/r_t;
            comp->rho0 = rho0;
            comp->sigma = r0*mw_sqrt(4.0*M_PI*rho0/9.0);
            comp->rho1 = rho0/((mw_exp(W0)*mw_erf(mw_sqrt(W0))) - mw_sqrt(4.0*W0/M_PI)*(1.0 + (2.0*W0/3.0)));
            comp->r_0 = r0;
            comp->mu = mu;
            comp->r_t = r_t;

            printf("\nKing model params: W0=%lf, M=%lf smu, rt=%lf kpc, rho0=%lf ||| mu=%lf, Rt=%lf\n", W0, comp->mass, comp->r_t, comp->rho0, mu, Rt);
            break;
        }
        case Plummer:
            break;
        case General_Hernquist:
            break;
        case Einasto:
        {
            real M = comp->mass;
            real rs = comp->scaleLength; // half mass radius
            real n = comp->n; // Einasto index
            
            real d = 0.0; // dimenstionless constant that depends on n and gurantees that rs is the half mass radius  
            real h = 0.0; //scale length     
            real const_gamma_func = 0.0;       
            
            // Referenced Baes 2022
            if (n > 1.0) {                                                                                                       
                d = 3.0 * n - 1.0 / 3.0                       
                    + 8.0 / (1215.0 * n)                               
                    + 184.0 / (229635.0 * sqr(n))                               
                    + 1048.0 / (31000725.0 * cube(n))                            
                    - 17557576.0 / (1242974068875.0 * mw_pow(n, 4.0));                      
            }                   
            else {                                                
                const real a1 = -0.4977745;
                const real a2 =  2.894682; 
                const real a3 = -2.369477;
                const real a4 =  1.852409;
                d = mw_pow(inv(mw_cbrt(2.0)) + a1*n + a2*sqr(n) + a3*cube(n) + a4*mw_pow(n, 4.0), inv(n));                  
            }                                                                                                          

            comp->h = rs / mw_pow(d, n);  
            comp->d = d;
            comp->const_gamma_func = GammaFunc(3.0 * n);    
            break;
        }
        default:
            break;
    }
}

static real king_rho_max(real r, real unused1, const Dwarf* comp, const Dwarf* unused_comp, mwbool unused2) 
{
    // finds the maximum of r^2*rho(r) for king profile to set the upper bound in radius sampling
    // unused1, unused_comp, unused2 are all unused, just there to match the required function input format for max_finder()
    return r * r * get_density(comp, r);
}

static inline real einasto_sampling_bound(const Dwarf* comp)
{
    /* Radius enclosing 99.9% of the Einasto mass, used as the rejection-sampling radial bound.
     * Uses the Wilson-Hilferty approximation to find the quantile of the Gamma distribution. */
    const real a = 3.0 * comp->n;
    const real z999 = 3.0902323061678135; // 99.9% quantile of the standard normal
    real t = 1.0 - 1.0 / (9.0 * a) + z999 / (3.0 * mw_sqrt(a)); 
    real x999 = a * cube(t); // 99.9% quantile of the Gamma distribution
    return comp->scaleLength * mw_pow(x999 / comp->d, comp->n);
}

real enclosed_comp_mass(const Dwarf* comp, real bound)
{
    /* Enclosed mass within a radial bound. 
     * Does not modify comp->mass  */

        real m = 0.0;
        real r = bound;
        real rs = comp->scaleLength;

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfloat-equal"
        if(comp->type == Cored)
        {
            const real r1 = comp->r1;
            const real p0 = comp->p0;
            const real rc = comp->rc;
            const real ps = comp->ps;
            const real rcut = comp->rcut;

            if (rcut != 0.0 && r > rcut)
            {                                                                                                                    
                const real pcut = comp->pcut;                                                                                   
                const real delta = comp->delta;                                                                                 
                const real rdecay = comp->rdecay;   
                const real const_gamma_func = comp->const_gamma_func;     
                const real m_nfw_r1 = comp->m_nfw_r1;
                const real m_iso_r1 = comp->m_iso_r1;
                const real m_nfw_cut = comp->m_nfw_cut;                                                                          
                m = comp->mcut_pref * (const_gamma_func - UpperIncompleteGammaFunc(delta + 3, r / rdecay)) + m_nfw_cut + m_iso_r1 - m_nfw_r1;                                           
            }                                                                                                                    
            else if (r <= r1)                                                                                                    
            {                                                                                                                    
                const real p0 = comp->p0;                                                                                       
                const real rc = comp->rc;                                                                                       
                m = 4.0 * M_PI * p0 * sqr(rc) * (r - rc * mw_atan(r / rc));                                                                                 
            }                                                                                                                    
            else                                                                                                                 
            {                                                                                                                    
                const real ps = comp->ps;                                                                                       
                const real rs = comp->scaleLength; 
                const real m_nfw_r1 = comp->m_nfw_r1;
                const real m_iso_r1 = comp->m_iso_r1;                                                                            
                m = 4.0 * M_PI * ps * cube(rs) * (mw_log(1.0 + r / rs) - r / (rs + r)) + m_iso_r1 - m_nfw_r1;                                                               
            }                                                                                                                                                     
        }
        else if(comp->type == NFW)
        {
            const real ps = comp->ps;
            const real rcut = comp->rcut;
            if (rcut != 0.0) {
                if (r > rcut)
                {
                    const real rdecay = comp->rdecay;
                    const real delta = comp->delta;
                    const real pcut = comp->pcut;
                    const real const_gamma_func = comp->const_gamma_func;
                    const real m_nfw_cut = comp->m_nfw_cut;
                    m = comp->mcut_pref * (const_gamma_func - UpperIncompleteGammaFunc(delta + 3, r / rdecay)) +  m_nfw_cut;
                }
                else
                {
                    m = 4.0 * M_PI * ps * cube(rs) * (mw_log((rs + r) / rs) - r / (rs + r));
                }
            }
            else
            {
                m = 4.0 * M_PI * ps * cube(rs) * (mw_log((rs + r) / rs) - r / (rs + r));
            }
        }
        else if (comp->type == Plummer)
        {
            const real a = comp->scaleLength;
            const real M = comp->mass;
            m = M * cube(r) * mw_pow(sqr(r) + sqr(a), -3.0/2.0);
        }
        else if (comp->type == General_Hernquist)
        {
            const real a = comp->scaleLength;
            const real M = comp->mass;
            m = M * sqr(r) / sqr(r + a);
        }
        else if (comp->type == King)
        {   
            // No analytical solution so taking the derivative numerically
            m = -sqr(r) * first_derivative(get_potential, r, comp);
        }
        else if (comp->type == Einasto)
        {
            const real M = comp->mass;
            const real rs = comp->scaleLength;
            const real n = comp->n;
            const real d = comp->d;
            const real const_gamma_func = comp->const_gamma_func;
            
            real s = mw_pow(d, n) * r / rs;
            real s_term = mw_pow(s, inv(n));
            m = M * (1 - (UpperIncompleteGammaFunc(3.0 * n, s_term) / const_gamma_func));
        }
#pragma GCC diagnostic pop
    return m;
}

/*      DWARF GENERATION        */
int nbGenerateMixedDwarfCore(lua_State* luaSt, dsfmt_t* prng, unsigned int nbody, unsigned int nbody_baryon,
                                     Dwarf* comp1,  Dwarf* comp2,
                                    mwbool __attribute__((unused)) ignore, mwvector rShift, mwvector vShift,
                                    real sampling_bound1, real sampling_bound2)
{
    /* generatePlummer: generate Plummer model initial conditions for test
    * runs, scaled to units such that M = -4E = G = 1 (Henon, Heggie,
    * etc).    See Aarseth, SJ, Henon, M, & Wielen, R (1974) Astr & Ap, 37,
    * 183.
    */
        unsigned int i = 0;
        unsigned int nbody_dark = nbody - nbody_baryon;
        int table = 0;
        Body b = EMPTY_BODY;
        real r = 0.0, v = 0.0;

        // Check to make sure that if mass is 0 for a component, the number of bodies is also 0 for that component and vice versa
        if ((comp2->mass == 0 && nbody_dark != 0) || (nbody_dark == 0 && comp2->mass != 0)) {
            luaL_error(luaSt, "Mass and number of bodies for comp2 are not consistent.");
        }

        if ((comp1->mass == 0 && nbody_baryon != 0) || (nbody_baryon == 0 && comp1->mass != 0)) {
            luaL_error(luaSt, "Mass and number of bodies for comp1 are not consistent.");
        }

        real * x  = mwCalloc(nbody, sizeof(real));
        real * y  = mwCalloc(nbody, sizeof(real));
        real * z  = mwCalloc(nbody, sizeof(real));
        real * vx = mwCalloc(nbody, sizeof(real));
        real * vy = mwCalloc(nbody, sizeof(real));
        real * vz = mwCalloc(nbody, sizeof(real));
        real * masses = mwCalloc(nbody, sizeof(real));

 
        mwvector vec = ZERO_VECTOR;


        real rscale_l = comp1->scaleLength; //comp1[1]; /*scale radius of the light component*/
        real rscale_d = comp2->scaleLength; //comp2[1]; /*scale radius of the dark component*/
        real bound1 = sampling_bound1;
        real bound2 = sampling_bound2;
        
        // If bound is not manually set, calculate the default bound based on the model type 
        if (bound1 == 0.0) {
            switch(comp1->type)
            {
                case Plummer:
                    /* 99.9% mass radius: r/a = sqrt(0.999^(2/3) / (1 - 0.999^(2/3))) */
                    bound1 = 38.71369177075227 * rscale_l;
                    break;
                case NFW:
                    if (comp1->rcut != 0.0) {
                        /* pcut * exp(-(r-rcut)/rdecay) = 1e-7 * ps */
                        bound1 = comp1->rcut - mw_log(1.0e-7 * comp1->ps / comp1->pcut) * comp1->rdecay;
                    }
                    else {
                        bound1 = 5.0 * comp1->r200;
                    }
                    break;
                case General_Hernquist:
                    /* 99% mass radius: r/a = sqrt(0.99) / (1 - sqrt(0.99)) */
                    bound1 = 198.49874371066198 * rscale_l;
                    break;
                case Cored:
                    if (comp1->rcut != 0.0) {
                        /* pcut * exp(-(r-rcut)/rdecay) = 1e-7 * ps */
                        bound1 = comp1->rcut - mw_log(1.0e-7 * comp1->ps / comp1->pcut) * comp1->rdecay;
                    }
                    else {
                        bound1 = 5.0 * comp1->r200;
                    }
                    break;
                case King:
                    bound1 = comp1->r_t; // no mass past King model tidal radius
                    // Current version will not properly assign velocities for a two component model where at least one is King model.
                    if (nbody_baryon > 0 && nbody_dark > 0) {
                        luaL_error(luaSt, "Current version does not support two component models with King profile.");
                    }
                    break;
                case Einasto:
                    bound1 = einasto_sampling_bound(comp1);
                    break;
                case InvalidDwarf:
                    break;
                default:
                    /* Set unused value to make compiler happy */
                    bound1 = 0.0;
                    break;
            }
        }

        // If bound is not manually set, calculate the default bound based on the model type 
        if (bound2 == 0.0) {
            switch(comp2->type)
            {
                case Plummer:
                    /* 99.9% mass radius: r/a = sqrt(0.999^(2/3) / (1 - 0.999^(2/3))) */
                    bound2 = 38.71369177075227 * rscale_d;
                    break;
                case NFW:
    #pragma GCC diagnostic push
    #pragma GCC diagnostic ignored "-Wfloat-equal"
                    if (comp2->rcut != 0.0) {
    #pragma GCC diagnostic pop
                        /* pcut * exp(-(r-rcut)/rdecay) = 1e-7 * ps */
                        bound2 = comp2->rcut - mw_log(1.0e-7 * comp2->ps / comp2->pcut) * comp2->rdecay;
                    }
                    else {
                        bound2 = 5.0 * comp2->r200;
                    }
                    break;
                case General_Hernquist:
                    /* 99% mass radius: r/a = sqrt(0.99) / (1 - sqrt(0.99)) */
                    bound2 = 198.49874371066198 * rscale_d;
                    break;
                case Cored:
    #pragma GCC diagnostic push
    #pragma GCC diagnostic ignored "-Wfloat-equal"
                    if (comp2->rcut != 0.0) {
    #pragma GCC diagnostic pop
                        /* pcut * exp(-(r-rcut)/rdecay) = 1e-7 * ps */
                        bound2 = comp2->rcut - mw_log(1.0e-7 * comp2->ps / comp2->pcut) * comp2->rdecay;
                    }
                    else {
                        bound2 = 5.0 * comp2->r200;
                    }
                    break;
                case King:
                    bound2 = comp2->r_t; // no mass past King model tidal radius
                    // Current version will not properly assign velocities for a two component model where at least one is King model.
                    if (nbody_baryon > 0 && nbody_dark > 0) {
                        luaL_error(luaSt, "Current version does not support two component models with King profile.");
                    }
                    break;
                case Einasto:
                    bound2 = einasto_sampling_bound(comp2);
                    break;
                case InvalidDwarf:
                    break;
                default:
                    /* Set unused value to make compiler happy */
                    bound2 = 0.0;
                    break;
            }
        }

        /* Particle masses use enclosed mass within the sampling bound; comp->mass is left unchanged. */
        real mass_l   = enclosed_comp_mass(comp1, bound1);
        real mass_d   = enclosed_comp_mass(comp2, bound2);
        real dwarf_mass __attribute__((unused)) = mass_l + mass_d;


    //---------------------------------------------------------------------------------------------------
        real mass_light_particle = 0.0;
        real mass_dark_particle = 0.0;

        if (nbody_baryon == 0) {
            mass_light_particle = 0;
        } else {
            mass_light_particle = mass_l / ((real) nbody_baryon);
        }
        if (nbody_dark == 0) {
            mass_dark_particle = 0;
        } else {
            mass_dark_particle = mass_d / ((real) nbody_dark);
        }
    //----------------------------------------------------------------------------------------------------

        
        /* dark matter type is TRUE or 1. Light matter type is False, or 0*/
        mwbool isdark = TRUE;
        mwbool islight = FALSE;


        /*finding the max of the individual components*/
        real rho_max_light = 0.0, rho_max_dark = 0.0;

        switch(comp1->type) //these are the analytic equations for the radius where r^2rho is max;
        {
            case Plummer:
                rho_max_light = mw_sqrt(2.0 / 3.0) * rscale_l;
                rho_max_light = sqr(rho_max_light) * get_density(comp1, rho_max_light);
                break;
            case NFW:
                rho_max_light = rscale_l;
                rho_max_light = sqr(rho_max_light) * get_density(comp1, rho_max_light);
                break;
            case General_Hernquist:
                rho_max_light = rscale_l / 2.0;
                rho_max_light = sqr(rho_max_light) * get_density(comp1, rho_max_light);
                break;
            case Cored:
                rho_max_light = (rscale_l > comp1->r1) ? rscale_l : comp1->r1;
                rho_max_light = sqr(rho_max_light) * get_density(comp1, rho_max_light);
                break;
            case King:
                rho_max_light = max_finder(king_rho_max, 0.0, comp1, comp1, FALSE, 0.0, 0.5*comp1->r_t, comp1->r_t, 50, 1.0e-4);
                break;
            case Einasto:
                rho_max_light = rscale_l * mw_pow(2.0 * comp1->n / comp1->d, comp1->n);
                rho_max_light = sqr(rho_max_light) * get_density(comp1, rho_max_light);
                break;
            case InvalidDwarf:
                break;
             default:
                /* Set unused value to make compiler happy */
                rho_max_light = 0.0;
                break;
        }

        switch(comp2->type) //these are the analytic equations for the radius where r^2rho is max;
        {
            case Plummer:
                rho_max_dark = mw_sqrt(2.0 / 3.0) * rscale_d;
                rho_max_dark = sqr(rho_max_dark) * get_density(comp2, rho_max_dark);
                break;
            case NFW:
                rho_max_dark = rscale_d;
                rho_max_dark = sqr(rho_max_dark) * get_density(comp2, rho_max_dark);
                break;
            case General_Hernquist:
                rho_max_dark = rscale_d / 2.0;
                rho_max_dark = sqr(rho_max_dark) * get_density(comp2, rho_max_dark);
                break;
            case Cored:
                rho_max_dark = (rscale_d > comp2->r1) ? rscale_d : comp2->r1;
                rho_max_dark = sqr(rho_max_dark) * get_density(comp2, rho_max_dark);
                break;
            case King:
                rho_max_dark = max_finder(king_rho_max, 0.0, comp2, comp2, TRUE, 0.0, 0.5*comp2->r_t, comp2->r_t, 50, 1.0e-4);
                break;
            case Einasto:
                rho_max_dark = rscale_d * mw_pow(2.0 * comp2->n / comp2->d, comp2->n);
                rho_max_dark = sqr(rho_max_dark) * get_density(comp2, rho_max_dark);
                break;
            case InvalidDwarf:
                break;
             default:
                /* Set unused value to make compiler happy */
                rho_max_dark = 0.0;
                break;
        }

        /*initializing particles:*/
        memset(&b, 0, sizeof(b));
        lua_createtable(luaSt, nbody, 0);
        table = lua_gettop(luaSt);
        int counter = 0;


        /*getting the radii and velocities for the bodies*/
        for (i = 0; i < nbody; i++)
        {
            counter = 0;
            do
            {

                if(i < nbody_baryon)
                {
                    r = r_mag(prng, comp1, rho_max_light, bound1);
                    masses[i] = mass_light_particle;
                }
                else if(i >= nbody_baryon)
                {
                    r = r_mag(prng, comp2, rho_max_dark, bound2);
                    masses[i] = mass_dark_particle;
                }
                /*to ensure that r is finite and nonzero*/
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfloat-equal"
                if(isinf(r) == FALSE && r != 0.0 && isnan(r) == FALSE)
                {
#pragma GCC diagnostic pop
                  break;
                }
                if(counter > 1000)
                {
                    exit(-1);
                }
                else
                {
                    counter++;
                }

            }while (1);
            counter = 0;
            do
            {
                if(i < nbody_baryon)
                {
                    mwbool isDark = FALSE;
                    v = vel_mag(r, comp1, comp2, isDark, prng);
                }
                else if(i >= nbody_baryon)
                {
                    mwbool isDark = TRUE;
                    v = vel_mag(r, comp1, comp2, isDark, prng);
                }
                /*to ensure that v is finite and nonzero*/
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfloat-equal"
                if(isinf(v) == FALSE && v != 0.0 && isnan(v) == FALSE)
                {
#pragma GCC diagnostic pop
                  break;
                }

                if(counter > 1000)
                {
                    exit(-1);
                }
                else
                {
                    counter++;
                }

            }while (1);
            vec = get_components(prng, v);
            vx[i] = vec.x;
            vy[i] = vec.y;
            vz[i] = vec.z;
            vec = get_components(prng, r);
            x[i] = vec.x;
            y[i] = vec.y;
            z[i] = vec.z;
        }


        /* getting the center of mass and momentum correction */
        cm_correction_by_comp(x, y, z, vx, vy, vz, masses, rShift, vShift, mass_l, 0, nbody_baryon); //corrects light component
        cm_correction_by_comp(x, y, z, vx, vy, vz, masses, rShift, vShift, mass_d, nbody_baryon, nbody); //corrects dark component
        //cm_correction(x, y, z, vx, vy, vz, masses, rShift, vShift, dwarf_mass, nbody);

        /* pushing the bodies */
        for (i = 0; i < nbody; i++)
        {
            b.bodynode.id   = i + 1;
            if(i < nbody_baryon)
            {
                b.bodynode.type = BODY(islight);
            }
            else if(i >= nbody_baryon)
            {
                b.bodynode.type = BODY(isdark);
            }

            b.bodynode.mass = masses[i];
            /*this actually gets the position and velocity vectors and pushes table of bodies*/
            /*They are meant to give the dwarf an initial position and vel*/
            /* you have to work for your bodynode */
            b.bodynode.pos.x = x[i];
            b.bodynode.pos.y = y[i];
            b.bodynode.pos.z = z[i];

            b.vel.x = vx[i];
            b.vel.y = vy[i];
            b.vel.z = vz[i];

            assert(nbPositionValid(b.bodynode.pos));
            pushBody(luaSt, &b);
            lua_rawseti(luaSt, table, i + 1);
        }

        /* go now and be free!*/
        free(x);
        free(y);
        free(z);
        free(vx);
        free(vy);
        free(vz);
        free(masses);

        return 1;

}

int nbGenerateMixedDwarf(lua_State* luaSt)
{
        static dsfmt_t* prng;
        static const mwvector* position = NULL;
        static const mwvector* velocity = NULL;
        static mwbool ignore;
        static real nbodyf = 0.0;
        static real nbody_baryonf = -1.0;
        static Dwarf* comp1 = NULL;
        static Dwarf* comp2 = NULL;
        static real samplingBounds[2] = {0.0, 0.0};
        static const MWNamedArg argTable[] =
        {
            { "nbody",                LUA_TNUMBER,     NULL,                    TRUE,    &nbodyf,            1 },
            { "nbody_baryon",         LUA_TNUMBER,     NULL,                    FALSE,   &nbody_baryonf,     1 },
            { "comp1",                LUA_TUSERDATA,   DWARF_TYPE,              TRUE,    &comp1,             1 },
            { "comp2",                LUA_TUSERDATA,   DWARF_TYPE,              TRUE,    &comp2,             1 },
            { "position",             LUA_TUSERDATA,   MWVECTOR_TYPE,           TRUE,    &position,          1 },
            { "velocity",             LUA_TUSERDATA,   MWVECTOR_TYPE,           TRUE,    &velocity,          1 },
            { "ignore",               LUA_TBOOLEAN,    NULL,                    FALSE,   &ignore,            1 },
            { "prng",                 LUA_TUSERDATA,   DSFMT_TYPE,              TRUE,    &prng,              1 },
            { "samplingBounds",       LUA_TTABLE,      REAL_TYPE,               FALSE,   samplingBounds,     2 },
            END_MW_NAMED_ARG

        };

        if (lua_gettop(luaSt) != 1)
            return luaL_argerror(luaSt, 1, "Expected 1 arguments");

        /* Reset samplingBounds to default dynamic values if omitted. */
        samplingBounds[0] = 0.0;
        samplingBounds[1] = 0.0;
        handleNamedArgumentTable(luaSt, argTable, 1);

        if (nbody_baryonf < 0){
            nbody_baryonf = nbodyf / 2;
        }

        return nbGenerateMixedDwarfCore(luaSt, prng, (unsigned int) nbodyf, (unsigned int) nbody_baryonf, comp1, comp2, ignore,
                                                                 *position, *velocity,
                                                                 samplingBounds[0], samplingBounds[1]);
}


void registerGenerateMixedDwarf(lua_State* luaSt)
{
    lua_register(luaSt, "generatemixeddwarf", nbGenerateMixedDwarf);
}


// As this code runs, know that it is running on the rotting corpses of a thousand bugs.