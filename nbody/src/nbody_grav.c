/*
 *  Copyright (c) 1993, 2001 Joshua E. Barnes, Honolulu, HI.
 *  Copyright (c) 2010-2011 Rensselaer Polytechnic Institute
 *  Copyright (c) 2010-2011 Matthew Arsenault
 *
 *  This file is part of Milkway@Home.
 *
 *  Milkway@Home is free software: you may copy, redistribute and/or modify it
 *  under the terms of the GNU General Public License as published by the
 *  Free Software Foundation, either version 3 of the License, or (at your
 *  option) any later version.
 *
 *  This file is distributed in the hope that it will be useful, but
 *  WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#include "nbody_priv.h"
#include "nbody_util.h"
#include "nbody_grav.h"
#include "nbody_grav_simd.h"
#include "milkyway_util.h"

#ifdef _OPENMP
  #include <omp.h>
#endif /* _OPENMP */


/*
 * nbodyGravity: Walk the tree starting at the root to do force
 * calculations.
 *
 *
 * Random notes:
 *   - Not inlined without inline from multiple calls in
 *     mapForceBody(). Measurably better with the inline, but only
 *     slightly.
 */

/* Gravity of one accepted node (body or far-enough cell, never the body
 * itself) on a body at distance dr (drSq = mw_sqrv(dr)): Plummer-softened
 * monopole plus, for a cell with useQuad, the quadrupole term. Shared by
 * both tree walks so they do identical arithmetic. */
static inline void nbGravityTerm(int quadTerm, real mass, real eps2, const NBodyQuadMatrix* quad,
                                 mwvector dr, real drSq, mwvector* acc)
{
    real drab, phii, mor3;

    /* Compute gravity */
    drSq += eps2;
    drab = mw_sqrt(drSq);
    phii = mass / drab;
    mor3 = phii / drSq;

    acc->x += mor3 * dr.x;
    acc->y += mor3 * dr.y;
    acc->z += mor3 * dr.z;

    if (quadTerm)          /* if cell, add quad term */
    {
        real dr5inv, drQdr, phiQ;
        mwvector Qdr = ZERO_VECTOR;

        /* form Q * dr */
        Qdr.x = quad->xx * dr.x + quad->xy * dr.y + quad->xz * dr.z;
        Qdr.y = quad->xy * dr.x + quad->yy * dr.y + quad->yz * dr.z;
        Qdr.z = quad->xz * dr.x + quad->yz * dr.y + quad->zz * dr.z;


        /* form dr * Q * dr */
        drQdr = Qdr.x * dr.x + Qdr.y * dr.y + Qdr.z * dr.z;

        dr5inv = 1.0 / (sqr(drSq) * drab);  /* form dr^-5 */

        /* get quad. part of phi */
        phiQ = 2.5 * (dr5inv * drQdr) / drSq;

        acc->x += phiQ * dr.x;
        acc->y += phiQ * dr.y;
        acc->z += phiQ * dr.z;

        /* acceleration */
        acc->x -= dr5inv * Qdr.x;
        acc->y -= dr5inv * Qdr.y;
        acc->z -= dr5inv * Qdr.z;
    }
}

static inline mwvector nbGravity(const NBodyCtx* ctx, NBodyState* st, const Body* p)
{
    mwbool skipSelf = FALSE;

    mwvector pos0 = Pos(p);
    mwvector acc0 = ZERO_VECTOR;

    const real* eps2_array = ctx->eps2;
    const int eps2_size = (int) ctx->eps2_size;
    const real eps2_min = ctx->eps2_min;         /* minimum softening for tree cells */
    const int p_index = p->eps2Index;            /* cached once at setup */

    const NBodyNode* q = (const NBodyNode*) st->tree.root; /* Start at the root */

    while (q != NULL)               /* while not at end of scan */
    {
        mwvector dr = mw_subv(Pos(q), pos0);   /* Then compute distance */
        real drSq = mw_sqrv(dr);               /* and distance squared */

        if (isBody(q) || (drSq >= Rcrit2(q)))      /* If is a body or far enough away to approximate */
        {
            if (mw_likely((const Body*) q != p))   /* self-interaction? */
            {
                /* swapping p and q yields the same value in eps2 */
                const real eps2 = isCell(q) ? eps2_min
                                            : eps2_array[((const Body*) q)->eps2Index * eps2_size + p_index];
                nbGravityTerm(ctx->useQuad && isCell(q), Mass(q), eps2, &Quad(q), dr, drSq, &acc0);
            }
            else
            {
                skipSelf = TRUE;   /* Encountered self */
            }

            q = Next(q);  /* Follow next link */
        }
        else
        {
             q = More(q); /* Follow to the next level if need to go deeper */
        }
    }

    if (!skipSelf)
    {
        /* If a body does not encounter itself in its traversal of the
         * tree, it is "tree incest" */

        nbReportTreeIncest(ctx, st);
    }

    return acc0;
}

/* ----- Linearised tree for the force walk -----
 *
 * The walk is limited by memory access, not arithmetic: it follows the
 * More/Next links through cells (allocated in insertion order) and leaf
 * Body structs (in bodytab, in generation order), so nearly every node
 * visit touches a different, unrelated cache line.
 *
 * Each step the tree is copied into a flat array in depth-first
 * (pre-)order, holding only what the walk reads: position, rcrit2, mass,
 * softening index and the index to continue at after accepting the node
 * (its subtree's end). Opening a cell is then "idx + 1" and accepting a
 * node "idx = next": the walk streams through memory in nearly linear
 * order. Quadrupole moments, needed only by accepted cells, sit in a
 * parallel array. The bodies are also processed in this order, so
 * neighbouring bodies (and each OpenMP chunk) walk nearly the same nodes
 * while they are cached. */
static int nbLinGrow(NBLinTree* t)
{
    int cap = t->cap ? 2 * t->cap : 4096;
    NBLinNode* nn = (NBLinNode*) realloc(t->node, (size_t) cap * sizeof(NBLinNode));
    if (!nn)
        return 1;
    t->node = nn;
    NBodyQuadMatrix* nq = (NBodyQuadMatrix*) realloc(t->quad, (size_t) cap * sizeof(NBodyQuadMatrix));
    if (!nq)
        return 1;
    t->quad = nq;
    t->cap = cap;
    return 0;
}

/* Append q's subtree in pre-order. A cell's children are More(q), then
 * Next() of each, up to Next(q) (how the tree is threaded). */
static int nbLinEmit(NBLinTree* t, const NBodyNode* q, const Body* bodies, int nbody, int depth)
{
    if (depth > 512 || (t->n == t->cap && nbLinGrow(t)))
        return 1;
    const int idx = t->n++;
    NBLinNode* ln = &t->node[idx];
    ln->x = Pos(q).x;
    ln->y = Pos(q).y;
    ln->z = Pos(q).z;
    ln->mass = Mass(q);
    if (isBody(q))
    {
        const ptrdiff_t bi = (const Body*) q - bodies;
        if (bi < 0 || bi >= nbody || t->nOrder >= nbody)
            return 1;
        ln->rcrit2 = 0.0;
        ln->body = (int) bi;
        ln->eps2Index = ((const Body*) q)->eps2Index;
        ln->next = idx + 1;
        t->order[t->nOrder++] = (int) bi;
        return 0;
    }

    ln->rcrit2 = Rcrit2(q);
    ln->body = -1;
    ln->eps2Index = 0;
    t->quad[idx] = Quad(q);
    {
        const NBodyNode* end = Next(q);
        const NBodyNode* c = More(q);
        while (c != end)
        {
            if (!c || nbLinEmit(t, c, bodies, nbody, depth + 1))
                return 1;
            c = Next(c);
        }
    }
    t->node[idx].next = t->n;   /* t->node may have moved: re-index */
    return 0;
}

/* Build the linear tree for this step; NULL = use the pointer walk. */
static const NBLinTree* nbLinTreeBuild(const NBodyState* st)
{
    static int enabled = -1;
    static NBLinTree t = { NULL, NULL, NULL, 0, 0, 0, 0 };
    const NBodyNode* root = (const NBodyNode*) st->tree.root;

    if (enabled < 0)
    {
        const char* e = getenv("NBODY_CPU_LINEAR_TREE");
        enabled = e ? (atoi(e) != 0) : 1;
    }
    if (!enabled || !root)
        return NULL;

    if (st->nbody > t.orderCap)
    {
        int* o = (int*) realloc(t.order, (size_t) st->nbody * sizeof(int));
        if (!o)
            return NULL;
        t.order = o;
        t.orderCap = st->nbody;
    }
    t.n = 0;
    t.nOrder = 0;
    if (nbLinEmit(&t, root, st->bodytab, st->nbody, 0) || t.nOrder != st->nbody)
        return NULL;
    return &t;
}

static inline mwvector nbGravityLinear(const NBodyCtx* ctx, NBodyState* st, const NBLinTree* t,
                                       int self, const Body* p)
{
    mwbool skipSelf = FALSE;

    mwvector pos0 = Pos(p);
    mwvector acc0 = ZERO_VECTOR;

    const real* eps2_array = ctx->eps2;
    const int eps2_size = (int) ctx->eps2_size;
    const real eps2_min = ctx->eps2_min;         /* minimum softening for tree cells */
    const int p_index = p->eps2Index;            /* cached once at setup */
    const int useQuad = ctx->useQuad;

    const NBLinNode* nodes = t->node;
    const int end = t->n;
    int idx = 0;                                 /* root */

    while (idx < end)
    {
        const NBLinNode* q = &nodes[idx];
        mwvector dr = pos0;                      /* dr = Pos(q) - pos0, as mw_subv */
        dr.x = q->x - pos0.x;
        dr.y = q->y - pos0.y;
        dr.z = q->z - pos0.z;
        const real drSq = mw_sqrv(dr);

        if (q->body >= 0 || (drSq >= q->rcrit2))   /* body, or cell far enough away */
        {
            if (mw_likely(q->body != self))
            {
                const int cell = (q->body < 0);
                const real eps2 = cell ? eps2_min : eps2_array[q->eps2Index * eps2_size + p_index];
                nbGravityTerm(useQuad && cell, q->mass, eps2, &t->quad[idx], dr, drSq, &acc0);
            }
            else
            {
                skipSelf = TRUE;
            }
            idx = q->next;
        }
        else
        {
            idx = idx + 1;                       /* open the cell: first child */
        }
    }

    if (!skipSelf)
    {
        /* If a body does not encounter itself in its traversal of the
         * tree, it is "tree incest" */

        nbReportTreeIncest(ctx, st);
    }

    return acc0;
}

/* External potential (and LMC) part of a body's acceleration, added to its
 * tree gravity a; as in nbMapForceBody's switch. */
static inline mwvector nbAddExternalAcc(const NBodyCtx* ctx, NBodyState* st, const Body* b, mwvector a,
                                        real barTime, int lmcfunction, mwvector LMCx,
                                        real lmcmass, real lmcscale, real lmcscale2)
{
    mwvector externAcc;
    switch (ctx->potentialType)
    {
        case EXTERNAL_POTENTIAL_DEFAULT:
            externAcc = mw_addv(nbExtAcceleration(&ctx->pot, Pos(b), barTime),
                                LMCAcceleration(lmcfunction, Pos(b), LMCx, lmcmass, lmcscale, lmcscale2));
            mw_incaddv(a, externAcc);
            return a;

        case EXTERNAL_POTENTIAL_NONE:
            return a;

        case EXTERNAL_POTENTIAL_CUSTOM_LUA:
            nbEvalPotentialClosure(st, Pos(b), &externAcc);
            mw_incaddv(externAcc, LMCAcceleration(lmcfunction, Pos(b), LMCx, lmcmass, lmcscale, lmcscale2));
            mw_incaddv(a, externAcc);
            return a;

        default:
            mw_fail("Bad external potential type: %d\n", ctx->potentialType);
    }
    return a;
}

static inline void nbMapForceBody(const NBodyCtx* ctx, NBodyState* st)
{
    int i, k;
    const int nbody = st->nbody;  /* Prevent reload on each loop */
    mwvector LMCx = ZERO_VECTOR;
    mwvector a = ZERO_VECTOR, externAcc = ZERO_VECTOR;
    const Body* b;
    real lmcmass, lmcscale, lmcscale2;
    int lmcfunction;

    const Body* bodies = mw_assume_aligned(st->bodytab, 16);
    mwvector* accels = mw_assume_aligned(st->acctab, 16);
    real curTime = st->step * ctx->timestep;
    real timeFromStart __attribute__((unused)) = (-1)*ctx->Ntsteps*ctx->timestep + curTime;

    //use previous calibration run to shift time and calibrate the bar
    real barTime = st->step * ctx->timestep - st->previousForwardTime;

    if (ctx->LMC) {
	    lmcfunction = round(ctx->LMCfunction);
        LMCx = st->LMCpos;
        lmcmass = ctx->LMCmass;
        lmcscale = ctx->LMCscale;
	    lmcscale2 = ctx->LMCscale2;
    }
    else {
        SET_VECTOR(LMCx,0.0,0.0,0.0);
	    lmcfunction = 1;
        lmcmass = 0.0;
        lmcscale = 1.0;
	    lmcscale2 = 1.0;
    }

    const NBLinTree* lin = nbLinTreeBuild(st);   /* NULL: pointer walk */
    const int* order = lin ? lin->order : NULL;
  #define NB_GRAVITY(c, s, idx, b) (lin ? nbGravityLinear((c), (s), lin, (idx), (b)) : nbGravity((c), (s), (b)))

    if (lin)
    {
        int w = 1;
        NBGravGroupFn groupFn = nbGravGroupFn(&w);
        if (ctx->eps2_size > NB_EPS2_ROWS_MAX)
            groupFn = NULL;   /* the kernels keep the eps2 rows in a fixed table */
        if (groupFn)
        {
            const int ngroups = (nbody + w - 1) / w;
            const int chunk = 128 / w;   /* 128 bodies per OpenMP chunk */
            int g;
          #ifdef _OPENMP
            #pragma omp parallel for private(g) schedule(dynamic, chunk)
          #endif
            for (g = 0; g < ngroups; ++g)
            {
                mwvector ag[8];
                const int nl = (nbody - w * g < w) ? nbody - w * g : w;
                int l;
                groupFn(ctx, st, lin, &order[w * g], nl, ag);
                for (l = 0; l < nl; ++l)
                {
                    const int bi = order[w * g + l];
                    accels[bi] = nbAddExternalAcc(ctx, st, &bodies[bi], ag[l], barTime,
                                                  lmcfunction, LMCx, lmcmass, lmcscale, lmcscale2);
                }
            }
            return;
        }
    }

  #ifdef _OPENMP
    #pragma omp parallel for private(i, k, b, a, externAcc) shared(bodies, accels) schedule(dynamic, 4096 / sizeof(accels[0]))
  #endif
    for (k = 0; k < nbody; ++k)      /* get force on each body */
    {
        i = order ? order[k] : k;
        /* Repeat the base hackGrav part in each case or else GCC's
         * -funswitch-loops doesn't happen. Without that this constant
         * gets checked on every body on every step which is dumb.  */
        switch (ctx->potentialType)
        {
            case EXTERNAL_POTENTIAL_DEFAULT:
                //mw_printf("DEFAULT POTENTIAL - TREE\n");
                b = &bodies[i];
                a = NB_GRAVITY(ctx, st, i, b);
                externAcc = mw_addv(nbExtAcceleration(&ctx->pot, Pos(b), barTime), LMCAcceleration(lmcfunction, Pos(b), LMCx, lmcmass, lmcscale, lmcscale2));
                /** WARNING!: Adding any code to this section may cause the checkpointing to randomly bug out. I'm not
                    sure what causes this, but if you ever plan to add another gravity calculation outside of a new potential,
                    take the time to manually test the checkpointing. It drove me nuts when I was trying to add the LMC as a
                    moving potential. **/
                mw_incaddv(a, externAcc);
                //real test = X(plummerAccel(Pos(b), LMCx, lmcmass, lmcscale));
    	        //if(test > 400) {
      		//   mw_printf("Plummer Additive Acceleration (X): %f\n", test);
      		//   printf("Plummer Additive Acceleration (X): %f\n", test);
    		//}
    

                accels[i] = a;
                break;

            case EXTERNAL_POTENTIAL_NONE:
                //mw_printf("NULL POTENTIAL - TREE\n");
                accels[i] = NB_GRAVITY(ctx, st, i, &bodies[i]);
                break;

            case EXTERNAL_POTENTIAL_CUSTOM_LUA:
                //mw_printf("CUSTOM POTENTIAL - TREE\n");
                a = NB_GRAVITY(ctx, st, i, &bodies[i]);
                nbEvalPotentialClosure(st, Pos(&bodies[i]), &externAcc);
                mw_incaddv(externAcc, LMCAcceleration(lmcfunction, Pos(&bodies[i]), LMCx, lmcmass, lmcscale, lmcscale2));
                mw_incaddv(a, externAcc);

                accels[i] = a;
                break;

            default:
                mw_fail("Bad external potential type: %d\n", ctx->potentialType);
        }
    }
}

#undef NB_GRAVITY

static mwvector nbGravity_Exact(const NBodyCtx* ctx, NBodyState* st, const Body* p)
{
    int i;
    const int nbody = st->nbody;
    mwvector a = ZERO_VECTOR;

    const real* eps2_array = ctx->eps2;
    const int eps2_size = (int) ctx->eps2_size;

    /* p is fixed for the whole call */
    const int p_index = p->eps2Index;

    for (i = 0; i < nbody; ++i)
    {
        const Body* b = &st->bodytab[i];
        int b_index = b->eps2Index;

        real eps2_val;
        eps2_val = eps2_array[b_index * eps2_size + p_index]; /* swapping p and b yields the same value in eps2 */

        mwvector dr = mw_subv(Pos(b), Pos(p));
        real drSq = mw_sqrv(dr) + eps2_val;

        real drab = mw_sqrt(drSq);
        real phii = Mass(b) / drab;
        real mor3 = phii / drSq;

        mw_incaddv(a, mw_mulvs(dr, mor3));
    }

    return a;
}

static inline void nbMapForceBody_Exact(const NBodyCtx* ctx, NBodyState* st)
{
    int i;
    const int nbody = st->nbody;  /* Prevent reload on each loop */
    mwvector LMCx = ZERO_VECTOR;
    mwvector a = ZERO_VECTOR, externAcc = ZERO_VECTOR;
    const Body* b;
    real lmcmass, lmcscale, lmcscale2;
    int lmcfunction;

    Body* bodies = mw_assume_aligned(st->bodytab, 16);
    mwvector* accels = mw_assume_aligned(st->acctab, 16);
    real curTime = st->step * ctx->timestep;
    real timeFromStart __attribute__((unused)) = -ctx->Ntsteps*ctx->timestep + curTime;
    real barTime = st->step * ctx->timestep - st->previousForwardTime;

    if (ctx->LMC) {
        LMCx = st->LMCpos;
        lmcmass = ctx->LMCmass;
        lmcscale = ctx->LMCscale;
	    lmcscale2 = ctx->LMCscale2;
        lmcfunction = round(ctx->LMCfunction);
    }
    else {
        SET_VECTOR(LMCx,0.0,0.0,0.0);
	    lmcfunction = 1;
        lmcmass = 0.0;
        lmcscale = 1.0;
	    lmcscale2 = 1.0;
    }

  #ifdef _OPENMP
    #pragma omp parallel for private(i, b, a, externAcc) shared(bodies, accels) schedule(dynamic, 4096 / sizeof(accels[0]))
  #endif

    for (i = 0; i < nbody; ++i)      /* get force on each body */
    {
        switch (ctx->potentialType)
        {
            case EXTERNAL_POTENTIAL_DEFAULT:
                //mw_printf("DEFAULT POTENTIAL - EXACT\n");
                b = &bodies[i];
                a = nbGravity_Exact(ctx, st, b);
                //mw_incaddv(a, nbExtAcceleration(&ctx->pot, Pos(b), curTime - ctx->timeBack));
                externAcc = mw_addv(nbExtAcceleration(&ctx->pot, Pos(b), barTime), LMCAcceleration(lmcfunction, Pos(b), LMCx, lmcmass, lmcscale, lmcscale2));
                mw_incaddv(a, externAcc);
                
                accels[i] = a;
                break;

            case EXTERNAL_POTENTIAL_NONE:
                //mw_printf("NULL POTENTIAL - EXACT\n");
                accels[i] = nbGravity_Exact(ctx, st, &bodies[i]);
                break;

            case EXTERNAL_POTENTIAL_CUSTOM_LUA:
                //mw_printf("CUSTOM POTENTIAL - EXACT\n");
                a = nbGravity_Exact(ctx, st, &bodies[i]);
                nbEvalPotentialClosure(st, Pos(&bodies[i]), &externAcc);
                mw_incaddv(externAcc, LMCAcceleration(lmcfunction, Pos(&bodies[i]), LMCx, lmcmass, lmcscale, lmcscale2));
                mw_incaddv(a, externAcc);

                accels[i] = a;
                break;

            default:
                mw_fail("Bad external potential type: %d\n", ctx->potentialType);
        }
    }
}

static inline NBodyStatus nbIncestStatusCheck(const NBodyCtx* ctx, const NBodyState* st)
{
    if (st->treeIncest)
    {
        return ctx->allowIncest ? NBODY_TREE_INCEST_NONFATAL : NBODY_TREE_INCEST_FATAL;
    }

    return NBODY_SUCCESS;
}

NBodyStatus nbGravMap(const NBodyCtx* ctx, NBodyState* st)
{
    NBodyStatus rc;

    if (mw_likely(ctx->criterion != Exact))
    {
        rc = nbMakeTree(ctx, st);
        if (nbStatusIsFatal(rc))
            return rc;

        nbMapForceBody(ctx, st);
    }
    else
    {
        nbMapForceBody_Exact(ctx, st);
    }

    if (st->potentialEvalError)
    {
        return NBODY_LUA_POTENTIAL_ERROR;
    }

    return nbIncestStatusCheck(ctx, st); /* Check if incest occured during step */
}

