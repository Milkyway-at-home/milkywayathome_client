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

/* AVX2 group walk: 4 bodies (see nbody_grav_simd.h). */

#include "nbody_priv.h"
#include "nbody_util.h"
#include "nbody_grav_simd.h"

#if NB_GRAV_AVX2

#include <immintrin.h>

__attribute__((target("avx2"), always_inline))
static inline int nbHMin4(__m128i v)
{
    v = _mm_min_epi32(v, _mm_shuffle_epi32(v, 0x4E));
    v = _mm_min_epi32(v, _mm_shuffle_epi32(v, 0xB1));
    return _mm_cvtsi128_si32(v);
}

/* acc[l] for the nl (1..4) bodies self[0..nl-1]. */
__attribute__((target("avx2")))
void nbGravityLinearAvx2(const NBodyCtx* ctx, NBodyState* st, const NBLinTree* t,
                             const int* self, int nl, mwvector* acc)
{
    const Body* bodies = st->bodytab;
    const real* eps2_array = ctx->eps2;
    const int eps2_size = (int) ctx->eps2_size;
    const __m256d eps2_min = _mm256_set1_pd(ctx->eps2_min);
    const int useQuad = ctx->useQuad;
    const NBLinNode* nodes = t->node;
    const NBodyQuadMatrix* quad = t->quad;
    const int end = t->n;

    double px[4], py[4], pz[4], ox[4], oy[4], oz[4];
    int si[4], pi[4], ps[4];
    /* eps2Row[k][l] = eps2_array[k * eps2_size + pi[l]]; eps2_size is at
     * most NB_EPS2_ROWS_MAX (nbMapForceBody uses the scalar walk otherwise) */
    double eps2Row[NB_EPS2_ROWS_MAX][4] __attribute__((aligned(32)));
    int l, k;
    for (l = 0; l < 4; ++l)
    {
        if (l < nl)
        {
            const Body* b = &bodies[self[l]];
            px[l] = Pos(b).x;
            py[l] = Pos(b).y;
            pz[l] = Pos(b).z;
            si[l] = self[l];
            pi[l] = b->eps2Index;
            ps[l] = 0;               /* root */
        }
        else                         /* unused lane: already at the end */
        {
            px[l] = py[l] = pz[l] = 0.0;
            si[l] = -2;
            pi[l] = 0;
            ps[l] = end;
        }
    }
    for (k = 0; k < eps2_size; ++k)
    {
        for (l = 0; l < 4; ++l)
            eps2Row[k][l] = eps2_array[k * eps2_size + pi[l]];
    }

    const __m256d x0 = _mm256_loadu_pd(px);
    const __m256d y0 = _mm256_loadu_pd(py);
    const __m256d z0 = _mm256_loadu_pd(pz);
    const __m128i selfv = _mm_loadu_si128((const __m128i*) si);
    __m128i posv = _mm_loadu_si128((const __m128i*) ps);
    __m256d ax = _mm256_setzero_pd();
    __m256d ay = _mm256_setzero_pd();
    __m256d az = _mm256_setzero_pd();
    int selfSeen = 0;            /* lane bits */

    int idx = nbHMin4(posv);
    while (idx < end)
    {
        const NBLinNode* q = &nodes[idx];
        const __m128i act = _mm_cmpeq_epi32(posv, _mm_set1_epi32(idx));
        const __m256d actd = _mm256_castsi256_pd(_mm256_cvtepi32_epi64(act));

        const __m256d dx = _mm256_sub_pd(_mm256_set1_pd(q->x), x0);
        const __m256d dy = _mm256_sub_pd(_mm256_set1_pd(q->y), y0);
        const __m256d dz = _mm256_sub_pd(_mm256_set1_pd(q->z), z0);
        /* mw_sqrv: z*z + (y*y + x*x) */
        const __m256d drSq = _mm256_add_pd(_mm256_mul_pd(dz, dz),
                                           _mm256_add_pd(_mm256_mul_pd(dy, dy), _mm256_mul_pd(dx, dx)));
        const int body = q->body;
        __m128i accI;            /* 32-bit lane mask: accepted */
        __m256d addm;            /* 64-bit lane mask: add the term */
        __m256d eps2;

        if (body >= 0)
        {
            const __m128i me = _mm_cmpeq_epi32(selfv, _mm_set1_epi32(body));
            accI = act;
            selfSeen |= _mm_movemask_ps(_mm_castsi128_ps(_mm_and_si128(me, act)));
            addm = _mm256_castsi256_pd(_mm256_cvtepi32_epi64(_mm_andnot_si128(me, act)));
            eps2 = _mm256_load_pd(eps2Row[q->eps2Index]);
        }
        else
        {
            addm = _mm256_and_pd(actd, _mm256_cmp_pd(drSq, _mm256_set1_pd(q->rcrit2), _CMP_GE_OQ));
            {
                /* 64-bit mask -> 32-bit lanes */
                const __m256i pk = _mm256_permutevar8x32_epi32(_mm256_castpd_si256(addm),
                                                               _mm256_setr_epi32(0, 2, 4, 6, 0, 2, 4, 6));
                accI = _mm256_castsi256_si128(pk);
            }
            eps2 = eps2_min;
        }

        if (_mm256_movemask_pd(addm))
        {
            const __m256d d = _mm256_add_pd(drSq, eps2);
            const __m256d drab = _mm256_sqrt_pd(d);
            const __m256d phii = _mm256_div_pd(_mm256_set1_pd(q->mass), drab);
            const __m256d mor3 = _mm256_div_pd(phii, d);

            ax = _mm256_add_pd(ax, _mm256_and_pd(_mm256_mul_pd(mor3, dx), addm));
            ay = _mm256_add_pd(ay, _mm256_and_pd(_mm256_mul_pd(mor3, dy), addm));
            az = _mm256_add_pd(az, _mm256_and_pd(_mm256_mul_pd(mor3, dz), addm));

            if (useQuad && body < 0)
            {
                const NBodyQuadMatrix* Q = &quad[idx];
                const __m256d qxx = _mm256_set1_pd(Q->xx), qxy = _mm256_set1_pd(Q->xy);
                const __m256d qxz = _mm256_set1_pd(Q->xz), qyy = _mm256_set1_pd(Q->yy);
                const __m256d qyz = _mm256_set1_pd(Q->yz), qzz = _mm256_set1_pd(Q->zz);

                /* (a + b) + c, as in nbGravityTerm */
                const __m256d Qx = _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(qxx, dx), _mm256_mul_pd(qxy, dy)),
                                                 _mm256_mul_pd(qxz, dz));
                const __m256d Qy = _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(qxy, dx), _mm256_mul_pd(qyy, dy)),
                                                 _mm256_mul_pd(qyz, dz));
                const __m256d Qz = _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(qxz, dx), _mm256_mul_pd(qyz, dy)),
                                                 _mm256_mul_pd(qzz, dz));
                const __m256d drQdr = _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(Qx, dx), _mm256_mul_pd(Qy, dy)),
                                                    _mm256_mul_pd(Qz, dz));
                const __m256d dr5inv = _mm256_div_pd(_mm256_set1_pd(1.0),
                                                     _mm256_mul_pd(_mm256_mul_pd(d, d), drab));
                const __m256d phiQ = _mm256_div_pd(_mm256_mul_pd(_mm256_set1_pd(2.5),
                                                                 _mm256_mul_pd(dr5inv, drQdr)), d);

                /* (a + p) - r per lane; +0.0 and -(+0.0) on the others */
                ax = _mm256_sub_pd(_mm256_add_pd(ax, _mm256_and_pd(_mm256_mul_pd(phiQ, dx), addm)),
                                   _mm256_and_pd(_mm256_mul_pd(dr5inv, Qx), addm));
                ay = _mm256_sub_pd(_mm256_add_pd(ay, _mm256_and_pd(_mm256_mul_pd(phiQ, dy), addm)),
                                   _mm256_and_pd(_mm256_mul_pd(dr5inv, Qy), addm));
                az = _mm256_sub_pd(_mm256_add_pd(az, _mm256_and_pd(_mm256_mul_pd(phiQ, dz), addm)),
                                   _mm256_and_pd(_mm256_mul_pd(dr5inv, Qz), addm));
            }
        }

        /* active lanes: accepted -> subtree end, opened -> first child.
         * accI is a subset of act, and posv == idx on act lanes. */
        {
            const __m128i step = _mm_add_epi32(_mm_and_si128(accI, _mm_set1_epi32(q->next - idx - 1)),
                                               _mm_set1_epi32(1));
            posv = _mm_add_epi32(posv, _mm_and_si128(act, step));
        }
        idx = nbHMin4(posv);
    }

    _mm256_storeu_pd(ox, ax);
    _mm256_storeu_pd(oy, ay);
    _mm256_storeu_pd(oz, az);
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

#endif /* NB_GRAV_AVX2 */
