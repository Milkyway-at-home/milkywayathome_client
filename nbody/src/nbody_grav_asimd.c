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

/* AArch64 Advanced SIMD group walk: 4 bodies (see nbody_grav_simd.h). */

#include "nbody_priv.h"
#include "nbody_util.h"
#include "nbody_grav_simd.h"

#if NB_GRAV_ASIMD

#include <arm_neon.h>

/* nbGravityLinear4 for AArch64 Advanced SIMD: 4 lanes as two float64x2_t
 * halves (h = 0: lanes 0-1, h = 1: lanes 2-3) sharing 32-bit lane state.
 * A leaf's softening values come from a per-group table of the eps2 rows.
 * Blends are bit selects (vbslq), so inactive lanes keep their
 * accumulator. */
static inline uint64x2_t nbNeonMask64(uint32x4_t m, int h)
{
    /* 0 / 0xffffffff -> 0 / all ones, by sign extension */
    const int32x2_t m2 = vreinterpret_s32_u32(h ? vget_high_u32(m) : vget_low_u32(m));
    return vreinterpretq_u64_s64(vmovl_s32(m2));
}

void nbGravityLinearAsimd(const NBodyCtx* ctx, NBodyState* st, const NBLinTree* t,
                                 const int* self, int nl, mwvector* acc)
{
    const Body* bodies = st->bodytab;
    const real* eps2_array = ctx->eps2;
    const int eps2_size = (int) ctx->eps2_size;
    const float64x2_t eps2_min = vdupq_n_f64(ctx->eps2_min);
    const int useQuad = ctx->useQuad;
    const NBLinNode* nodes = t->node;
    const NBodyQuadMatrix* quad = t->quad;
    const int end = t->n;

    double px[4], py[4], pz[4], ox[4], oy[4], oz[4];
    int32_t si[4], pi[4], ps[4];
    uint32_t seen[4];
    /* eps2Row[k][l] = eps2_array[k * eps2_size + pi[l]]; eps2_size is at
     * most NB_EPS2_ROWS_MAX (nbMapForceBody uses the scalar walk otherwise) */
    double eps2Row[NB_EPS2_ROWS_MAX][4] __attribute__((aligned(16)));
    int l, h, k;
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

    float64x2_t x0[2], y0[2], z0[2], ax[2], ay[2], az[2];
    for (h = 0; h < 2; ++h)
    {
        x0[h] = vld1q_f64(&px[2 * h]);
        y0[h] = vld1q_f64(&py[2 * h]);
        z0[h] = vld1q_f64(&pz[2 * h]);
        ax[h] = ay[h] = az[h] = vdupq_n_f64(0.0);
    }
    const int32x4_t selfv = vld1q_s32(si);
    int32x4_t posv = vld1q_s32(ps);
    uint32x4_t selfSeen = vdupq_n_u32(0);

    int idx = vminvq_s32(posv);
    while (idx < end)
    {
        const NBLinNode* q = &nodes[idx];
        const uint32x4_t act = vceqq_s32(posv, vdupq_n_s32(idx));
        const int body = q->body;
        float64x2_t dx[2], dy[2], dz[2], drSq[2], eps2[2];
        uint64x2_t addm[2];      /* 64-bit lane mask: add the term */
        uint32x4_t accm;         /* 32-bit lane mask: accepted */

        for (h = 0; h < 2; ++h)
        {
            dx[h] = vsubq_f64(vdupq_n_f64(q->x), x0[h]);
            dy[h] = vsubq_f64(vdupq_n_f64(q->y), y0[h]);
            dz[h] = vsubq_f64(vdupq_n_f64(q->z), z0[h]);
            /* mw_sqrv: z*z + (y*y + x*x) */
            drSq[h] = vaddq_f64(vmulq_f64(dz[h], dz[h]),
                                vaddq_f64(vmulq_f64(dy[h], dy[h]), vmulq_f64(dx[h], dx[h])));
        }

        if (body >= 0)
        {
            const uint32x4_t me = vceqq_s32(selfv, vdupq_n_s32(body));
            const uint32x4_t add32 = vbicq_u32(act, me);   /* act & ~me */
            const double* row = eps2Row[q->eps2Index];
            accm = act;
            selfSeen = vorrq_u32(selfSeen, vandq_u32(me, act));
            for (h = 0; h < 2; ++h)
            {
                addm[h] = nbNeonMask64(add32, h);
                eps2[h] = vld1q_f64(&row[2 * h]);
            }
        }
        else
        {
            const float64x2_t rcrit2 = vdupq_n_f64(q->rcrit2);
            for (h = 0; h < 2; ++h)
            {
                addm[h] = vandq_u64(nbNeonMask64(act, h), vcgeq_f64(drSq[h], rcrit2));
                eps2[h] = eps2_min;
            }
            accm = vcombine_u32(vmovn_u64(addm[0]), vmovn_u64(addm[1]));
        }

        if (vmaxvq_u32(vcombine_u32(vmovn_u64(addm[0]), vmovn_u64(addm[1]))))
        {
            const float64x2_t mass = vdupq_n_f64(q->mass);
            const NBodyQuadMatrix* Q = (useQuad && body < 0) ? &quad[idx] : NULL;
            for (h = 0; h < 2; ++h)
            {
                const uint64x2_t m = addm[h];
                const float64x2_t d = vaddq_f64(drSq[h], eps2[h]);
                const float64x2_t drab = vsqrtq_f64(d);
                const float64x2_t phii = vdivq_f64(mass, drab);
                const float64x2_t mor3 = vdivq_f64(phii, d);

                ax[h] = vbslq_f64(m, vaddq_f64(ax[h], vmulq_f64(mor3, dx[h])), ax[h]);
                ay[h] = vbslq_f64(m, vaddq_f64(ay[h], vmulq_f64(mor3, dy[h])), ay[h]);
                az[h] = vbslq_f64(m, vaddq_f64(az[h], vmulq_f64(mor3, dz[h])), az[h]);

                if (Q)
                {
                    const float64x2_t qxx = vdupq_n_f64(Q->xx), qxy = vdupq_n_f64(Q->xy);
                    const float64x2_t qxz = vdupq_n_f64(Q->xz), qyy = vdupq_n_f64(Q->yy);
                    const float64x2_t qyz = vdupq_n_f64(Q->yz), qzz = vdupq_n_f64(Q->zz);

                    /* (a + b) + c, as in nbGravityTerm */
                    const float64x2_t Qx = vaddq_f64(vaddq_f64(vmulq_f64(qxx, dx[h]), vmulq_f64(qxy, dy[h])),
                                                     vmulq_f64(qxz, dz[h]));
                    const float64x2_t Qy = vaddq_f64(vaddq_f64(vmulq_f64(qxy, dx[h]), vmulq_f64(qyy, dy[h])),
                                                     vmulq_f64(qyz, dz[h]));
                    const float64x2_t Qz = vaddq_f64(vaddq_f64(vmulq_f64(qxz, dx[h]), vmulq_f64(qyz, dy[h])),
                                                     vmulq_f64(qzz, dz[h]));
                    const float64x2_t drQdr = vaddq_f64(vaddq_f64(vmulq_f64(Qx, dx[h]), vmulq_f64(Qy, dy[h])),
                                                        vmulq_f64(Qz, dz[h]));
                    const float64x2_t dr5inv = vdivq_f64(vdupq_n_f64(1.0), vmulq_f64(vmulq_f64(d, d), drab));
                    const float64x2_t phiQ = vdivq_f64(vmulq_f64(vdupq_n_f64(2.5), vmulq_f64(dr5inv, drQdr)), d);

                    ax[h] = vbslq_f64(m, vsubq_f64(vaddq_f64(ax[h], vmulq_f64(phiQ, dx[h])),
                                                   vmulq_f64(dr5inv, Qx)), ax[h]);
                    ay[h] = vbslq_f64(m, vsubq_f64(vaddq_f64(ay[h], vmulq_f64(phiQ, dy[h])),
                                                   vmulq_f64(dr5inv, Qy)), ay[h]);
                    az[h] = vbslq_f64(m, vsubq_f64(vaddq_f64(az[h], vmulq_f64(phiQ, dz[h])),
                                                   vmulq_f64(dr5inv, Qz)), az[h]);
                }
            }
        }

        /* active lanes: accepted -> subtree end, opened -> first child */
        {
            const int32x4_t nextv = vbslq_s32(accm, vdupq_n_s32(q->next), vdupq_n_s32(idx + 1));
            posv = vbslq_s32(act, nextv, posv);
        }
        idx = vminvq_s32(posv);
    }

    vst1q_u32(seen, selfSeen);
    for (h = 0; h < 2; ++h)
    {
        vst1q_f64(&ox[2 * h], ax[h]);
        vst1q_f64(&oy[2 * h], ay[h]);
        vst1q_f64(&oz[2 * h], az[h]);
    }
    for (l = 0; l < nl; ++l)
    {
        mwvector a = ZERO_VECTOR;
        a.x = ox[l];
        a.y = oy[l];
        a.z = oz[l];
        acc[l] = a;
        if (!seen[l])
            nbReportTreeIncest(ctx, st);
    }
}

#endif /* NB_GRAV_ASIMD */
