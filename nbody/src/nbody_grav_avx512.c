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

/* AVX-512 group walk: 8 bodies (see nbody_grav_simd.h). */

#include "nbody_priv.h"
#include "nbody_util.h"
#include "nbody_grav_simd.h"

#if NB_GRAV_AVX512

#include <immintrin.h>

__attribute__((target("avx512f,avx512vl"), always_inline))
static inline int nbHMin8(__m256i v)
{
    __m128i m = _mm_min_epi32(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
    m = _mm_min_epi32(m, _mm_shuffle_epi32(m, 0x4E));
    m = _mm_min_epi32(m, _mm_shuffle_epi32(m, 0xB1));
    return _mm_cvtsi128_si32(m);
}

/* nbGravityLinear4 with 8 lanes: acc[l] for the nl (1..8) bodies
 * self[0..nl-1]. Lane masks are AVX-512 mask registers; masked adds leave
 * inactive lanes unchanged, like the AVX2 blends. */
__attribute__((target("avx512f,avx512vl")))
void nbGravityLinearAvx512(const NBodyCtx* ctx, NBodyState* st, const NBLinTree* t,
                             const int* self, int nl, mwvector* acc)
{
    const Body* bodies = st->bodytab;
    const real* eps2_array = ctx->eps2;
    const int eps2_size = (int) ctx->eps2_size;
    const __m512d eps2_min = _mm512_set1_pd(ctx->eps2_min);
    const int useQuad = ctx->useQuad;
    const NBLinNode* nodes = t->node;
    const NBodyQuadMatrix* quad = t->quad;
    const int end = t->n;

    double px[8], py[8], pz[8], ox[8], oy[8], oz[8];
    int si[8], pi[8], ps[8];
    /* eps2Row[k][l] = eps2_array[k * eps2_size + pi[l]]; eps2_size is at
     * most NB_EPS2_ROWS_MAX (nbMapForceBody uses the scalar walk otherwise) */
    double eps2Row[NB_EPS2_ROWS_MAX][8] __attribute__((aligned(64)));
    int l, k;
    for (l = 0; l < 8; ++l)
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
        for (l = 0; l < 8; ++l)
            eps2Row[k][l] = eps2_array[k * eps2_size + pi[l]];
    }

    const __m512d x0 = _mm512_loadu_pd(px);
    const __m512d y0 = _mm512_loadu_pd(py);
    const __m512d z0 = _mm512_loadu_pd(pz);
    const __m256i selfv = _mm256_loadu_si256((const __m256i*) si);
    __m256i posv = _mm256_loadu_si256((const __m256i*) ps);
    __m512d ax = _mm512_setzero_pd();
    __m512d ay = _mm512_setzero_pd();
    __m512d az = _mm512_setzero_pd();
    __mmask8 selfSeen = 0;

    int idx = nbHMin8(posv);
    while (idx < end)
    {
        const NBLinNode* q = &nodes[idx];
        const __mmask8 act = _mm256_cmpeq_epi32_mask(posv, _mm256_set1_epi32(idx));

        const __m512d dx = _mm512_sub_pd(_mm512_set1_pd(q->x), x0);
        const __m512d dy = _mm512_sub_pd(_mm512_set1_pd(q->y), y0);
        const __m512d dz = _mm512_sub_pd(_mm512_set1_pd(q->z), z0);
        /* mw_sqrv: z*z + (y*y + x*x) */
        const __m512d drSq = _mm512_add_pd(_mm512_mul_pd(dz, dz),
                                           _mm512_add_pd(_mm512_mul_pd(dy, dy), _mm512_mul_pd(dx, dx)));
        const int body = q->body;
        __mmask8 accm;           /* accepted */
        __mmask8 addm;           /* add the term */
        __m512d eps2;

        if (body >= 0)
        {
            const __mmask8 me = _mm256_cmpeq_epi32_mask(selfv, _mm256_set1_epi32(body));
            accm = act;
            selfSeen |= (__mmask8) (me & act);
            addm = (__mmask8) (act & ~me);
            eps2 = _mm512_load_pd(eps2Row[q->eps2Index]);
        }
        else
        {
            addm = _mm512_mask_cmp_pd_mask(act, drSq, _mm512_set1_pd(q->rcrit2), _CMP_GE_OQ);
            accm = addm;
            eps2 = eps2_min;
        }

        if (addm)
        {
            const __m512d d = _mm512_add_pd(drSq, eps2);
            const __m512d drab = _mm512_sqrt_pd(d);
            const __m512d phii = _mm512_div_pd(_mm512_set1_pd(q->mass), drab);
            const __m512d mor3 = _mm512_div_pd(phii, d);

            ax = _mm512_mask_add_pd(ax, addm, ax, _mm512_mul_pd(mor3, dx));
            ay = _mm512_mask_add_pd(ay, addm, ay, _mm512_mul_pd(mor3, dy));
            az = _mm512_mask_add_pd(az, addm, az, _mm512_mul_pd(mor3, dz));

            if (useQuad && body < 0)
            {
                const NBodyQuadMatrix* Q = &quad[idx];
                const __m512d qxx = _mm512_set1_pd(Q->xx), qxy = _mm512_set1_pd(Q->xy);
                const __m512d qxz = _mm512_set1_pd(Q->xz), qyy = _mm512_set1_pd(Q->yy);
                const __m512d qyz = _mm512_set1_pd(Q->yz), qzz = _mm512_set1_pd(Q->zz);

                /* (a + b) + c, as in nbGravityTerm */
                const __m512d Qx = _mm512_add_pd(_mm512_add_pd(_mm512_mul_pd(qxx, dx), _mm512_mul_pd(qxy, dy)),
                                                 _mm512_mul_pd(qxz, dz));
                const __m512d Qy = _mm512_add_pd(_mm512_add_pd(_mm512_mul_pd(qxy, dx), _mm512_mul_pd(qyy, dy)),
                                                 _mm512_mul_pd(qyz, dz));
                const __m512d Qz = _mm512_add_pd(_mm512_add_pd(_mm512_mul_pd(qxz, dx), _mm512_mul_pd(qyz, dy)),
                                                 _mm512_mul_pd(qzz, dz));
                const __m512d drQdr = _mm512_add_pd(_mm512_add_pd(_mm512_mul_pd(Qx, dx), _mm512_mul_pd(Qy, dy)),
                                                    _mm512_mul_pd(Qz, dz));
                const __m512d dr5inv = _mm512_div_pd(_mm512_set1_pd(1.0),
                                                     _mm512_mul_pd(_mm512_mul_pd(d, d), drab));
                const __m512d phiQ = _mm512_div_pd(_mm512_mul_pd(_mm512_set1_pd(2.5),
                                                                 _mm512_mul_pd(dr5inv, drQdr)), d);

                ax = _mm512_mask_sub_pd(ax, addm, _mm512_add_pd(ax, _mm512_mul_pd(phiQ, dx)),
                                        _mm512_mul_pd(dr5inv, Qx));
                ay = _mm512_mask_sub_pd(ay, addm, _mm512_add_pd(ay, _mm512_mul_pd(phiQ, dy)),
                                        _mm512_mul_pd(dr5inv, Qy));
                az = _mm512_mask_sub_pd(az, addm, _mm512_add_pd(az, _mm512_mul_pd(phiQ, dz)),
                                        _mm512_mul_pd(dr5inv, Qz));
            }
        }

        /* active lanes: accepted -> subtree end, opened -> first child */
        {
            const __m256i nextv = _mm256_mask_blend_epi32(accm, _mm256_set1_epi32(idx + 1),
                                                          _mm256_set1_epi32(q->next));
            posv = _mm256_mask_blend_epi32(act, posv, nextv);
        }
        idx = nbHMin8(posv);
    }

    _mm512_storeu_pd(ox, ax);
    _mm512_storeu_pd(oy, ay);
    _mm512_storeu_pd(oz, az);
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

#endif /* NB_GRAV_AVX512 */
