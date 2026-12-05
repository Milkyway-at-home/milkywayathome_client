/*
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

/* SSE4.1 group walk: 2 bodies in one __m128d (see nbody_grav_simd.h).
 *
 * Meant for cores with 128-bit vector units (Intel E-cores), where a
 * 256-bit op is split in two: 2 lanes use the full width without the
 * split, and two neighbouring bodies' walks diverge less than four.
 *
 * The two lane positions live in general registers: the next node is
 * min(p0, p1) and each lane's step a scalar select, so the walk's
 * dependency chain has no vector shuffles or vector -> GPR moves except
 * one movmskpd for a cell's accept decision.
 *
 * eps2 comes from a per-group row table, accumulators are updated with
 * masks (see nbody_grav_avx2.c for why that is bit-identical). */

#include "nbody_priv.h"
#include "nbody_util.h"
#include "nbody_grav_simd.h"

#if NB_GRAV_SSE

#include <smmintrin.h>

/* acc[l] for the nl (1..2) bodies self[0..nl-1]. */
__attribute__((target("sse4.1")))
void nbGravityLinearSse(const NBodyCtx* ctx, NBodyState* st, const NBLinTree* t,
                        const int* self, int nl, mwvector* acc)
{
    const Body* bodies = st->bodytab;
    const real* eps2_array = ctx->eps2;
    const int eps2_size = (int) ctx->eps2_size;
    const __m128d eps2_min = _mm_set1_pd(ctx->eps2_min);
    const int useQuad = ctx->useQuad;
    const NBLinNode* nodes = t->node;
    const NBodyQuadMatrix* quad = t->quad;
    const int end = t->n;

    double px[2], py[2], pz[2], ox[2], oy[2], oz[2];
    int pi[2];
    /* eps2Row[k][l] = eps2_array[k * eps2_size + pi[l]]; eps2_size is at
     * most NB_EPS2_ROWS_MAX (nbMapForceBody uses the scalar walk otherwise) */
    double eps2Row[NB_EPS2_ROWS_MAX][2] __attribute__((aligned(16)));
    int l, k;
    for (l = 0; l < 2; ++l)
    {
        if (l < nl)
        {
            const Body* b = &bodies[self[l]];
            px[l] = Pos(b).x;
            py[l] = Pos(b).y;
            pz[l] = Pos(b).z;
            pi[l] = b->eps2Index;
        }
        else
        {
            px[l] = py[l] = pz[l] = 0.0;
            pi[l] = 0;
        }
    }
    for (k = 0; k < eps2_size; ++k)
    {
        eps2Row[k][0] = eps2_array[k * eps2_size + pi[0]];
        eps2Row[k][1] = eps2_array[k * eps2_size + pi[1]];
    }

    const __m128d x0 = _mm_loadu_pd(px);
    const __m128d y0 = _mm_loadu_pd(py);
    const __m128d z0 = _mm_loadu_pd(pz);
    const int s0 = self[0];
    const int s1 = (nl > 1) ? self[1] : -2;
    int p0 = 0;                          /* root */
    int p1 = (nl > 1) ? 0 : end;         /* unused lane: already at the end */
    __m128d ax = _mm_setzero_pd();
    __m128d ay = _mm_setzero_pd();
    __m128d az = _mm_setzero_pd();
    int selfSeen = 0;                    /* lane bits */

    int idx = 0;
    while (idx < end)
    {
        const NBLinNode* q = &nodes[idx];
        const int a0 = (p0 == idx);
        const int a1 = (p1 == idx);

        const __m128d dx = _mm_sub_pd(_mm_set1_pd(q->x), x0);
        const __m128d dy = _mm_sub_pd(_mm_set1_pd(q->y), y0);
        const __m128d dz = _mm_sub_pd(_mm_set1_pd(q->z), z0);
        /* mw_sqrv: z*z + (y*y + x*x) */
        const __m128d drSq = _mm_add_pd(_mm_mul_pd(dz, dz),
                                        _mm_add_pd(_mm_mul_pd(dy, dy), _mm_mul_pd(dx, dx)));
        const int body = q->body;
        int accBits;                     /* lanes that move to q->next */
        int addBits;                     /* lanes that add the term */
        __m128d eps2;

        if (body >= 0)
        {
            const int me0 = a0 & (body == s0);
            const int me1 = a1 & (body == s1);
            accBits = a0 | (a1 << 1);
            selfSeen |= me0 | (me1 << 1);
            addBits = accBits & ~(me0 | (me1 << 1));
            eps2 = _mm_load_pd(eps2Row[q->eps2Index]);
        }
        else
        {
            accBits = (a0 | (a1 << 1)) & _mm_movemask_pd(_mm_cmpge_pd(drSq, _mm_set1_pd(q->rcrit2)));
            addBits = accBits;
            eps2 = eps2_min;
        }

        if (addBits)
        {
            const __m128d addm = _mm_castsi128_pd(_mm_set_epi64x(-(long long) (addBits >> 1),
                                                                 -(long long) (addBits & 1)));
            const __m128d d = _mm_add_pd(drSq, eps2);
            const __m128d drab = _mm_sqrt_pd(d);
            const __m128d phii = _mm_div_pd(_mm_set1_pd(q->mass), drab);
            const __m128d mor3 = _mm_div_pd(phii, d);

            ax = _mm_add_pd(ax, _mm_and_pd(_mm_mul_pd(mor3, dx), addm));
            ay = _mm_add_pd(ay, _mm_and_pd(_mm_mul_pd(mor3, dy), addm));
            az = _mm_add_pd(az, _mm_and_pd(_mm_mul_pd(mor3, dz), addm));

            if (useQuad && body < 0)
            {
                const NBodyQuadMatrix* Q = &quad[idx];
                const __m128d qxx = _mm_set1_pd(Q->xx), qxy = _mm_set1_pd(Q->xy);
                const __m128d qxz = _mm_set1_pd(Q->xz), qyy = _mm_set1_pd(Q->yy);
                const __m128d qyz = _mm_set1_pd(Q->yz), qzz = _mm_set1_pd(Q->zz);

                /* (a + b) + c, as in nbGravityTerm */
                const __m128d Qx = _mm_add_pd(_mm_add_pd(_mm_mul_pd(qxx, dx), _mm_mul_pd(qxy, dy)),
                                              _mm_mul_pd(qxz, dz));
                const __m128d Qy = _mm_add_pd(_mm_add_pd(_mm_mul_pd(qxy, dx), _mm_mul_pd(qyy, dy)),
                                              _mm_mul_pd(qyz, dz));
                const __m128d Qz = _mm_add_pd(_mm_add_pd(_mm_mul_pd(qxz, dx), _mm_mul_pd(qyz, dy)),
                                              _mm_mul_pd(qzz, dz));
                const __m128d drQdr = _mm_add_pd(_mm_add_pd(_mm_mul_pd(Qx, dx), _mm_mul_pd(Qy, dy)),
                                                 _mm_mul_pd(Qz, dz));
                const __m128d dr5inv = _mm_div_pd(_mm_set1_pd(1.0), _mm_mul_pd(_mm_mul_pd(d, d), drab));
                const __m128d phiQ = _mm_div_pd(_mm_mul_pd(_mm_set1_pd(2.5), _mm_mul_pd(dr5inv, drQdr)), d);

                ax = _mm_sub_pd(_mm_add_pd(ax, _mm_and_pd(_mm_mul_pd(phiQ, dx), addm)),
                                _mm_and_pd(_mm_mul_pd(dr5inv, Qx), addm));
                ay = _mm_sub_pd(_mm_add_pd(ay, _mm_and_pd(_mm_mul_pd(phiQ, dy), addm)),
                                _mm_and_pd(_mm_mul_pd(dr5inv, Qy), addm));
                az = _mm_sub_pd(_mm_add_pd(az, _mm_and_pd(_mm_mul_pd(phiQ, dz), addm)),
                                _mm_and_pd(_mm_mul_pd(dr5inv, Qz), addm));
            }
        }

        /* active lanes: accepted -> subtree end, opened -> first child */
        {
            const int next = q->next;
            const int open = idx + 1;
            if (a0)
                p0 = (accBits & 1) ? next : open;
            if (a1)
                p1 = (accBits & 2) ? next : open;
        }
        idx = (p0 < p1) ? p0 : p1;
    }

    _mm_storeu_pd(ox, ax);
    _mm_storeu_pd(oy, ay);
    _mm_storeu_pd(oz, az);
    for (l = 0; l < nl; ++l)
    {
        mwvector a = ZERO_VECTOR;
        a.x = ox[l];
        a.y = oy[l];
        a.z = oz[l];
        acc[l] = a;
        if (!(selfSeen & (1 << l)))
            nbReportTreeIncest(ctx, st);
    }
}

#endif /* NB_GRAV_SSE */
