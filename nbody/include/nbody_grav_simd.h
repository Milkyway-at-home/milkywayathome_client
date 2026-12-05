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

#ifndef _NBODY_GRAV_SIMD_H_
#define _NBODY_GRAV_SIMD_H_

#include "nbody_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Linearised tree for the force walk (built in nbody_grav.c, see
 * nbLinTreeBuild): nodes in depth-first pre-order. */
typedef struct
{
    real x, y, z;      /* Pos */
    real rcrit2;       /* cells only */
    real mass;
    int next;          /* index after this node's subtree */
    int body;          /* body index; -1 for a cell */
    int eps2Index;     /* bodies only */
} NBLinNode;

typedef struct
{
    NBLinNode* node;
    NBodyQuadMatrix* quad;   /* per node; cells only */
    int* order;              /* body indices in tree order */
    int n, cap, nOrder, orderCap;
} NBLinTree;

/* ----- SIMD: a group of bodies walks the linear tree together -----
 *
 * Each lane is one body and keeps its own position in the walk (pos[l],
 * exactly the idx of nbGravityLinear). The group always processes the
 * smallest pos; lanes whose pos is further on are idle for that node.
 * Since a pre-order walk only moves forward, every lane visits exactly
 * the nodes of its scalar walk, in the same order, with the same
 * accept/open decisions. Per lane the arithmetic is the same IEEE double
 * operations in the same order as nbGravityTerm (packed sqrt/div/mul/add
 * are correctly rounded like the scalar ones; no FMA, -ffp-contract=off),
 * and an idle or skipping lane's accumulator is left unchanged by a
 * blend / masked op. So each body's acceleration is bit-identical, for
 * every variant.
 *
 * Bodies come in tree order, so the lanes are spatial neighbours whose
 * walks mostly coincide: each node is loaded once for the whole group.
 *
 * Variants (group width):
 *   none    scalar linear walk
 *   sse4    x86-64 SSE4.1, 2 bodies in one __m128d
 *   avx2    x86-64, 4 bodies in one __m256d
 *   avx512  x86-64 AVX-512F+VL, 8 bodies in one __m512d
 *   asimd   AArch64 Advanced SIMD, 4 bodies in two float64x2_t
 *
 * Kernels: nbody_grav_sse.c, nbody_grav_avx2.c, nbody_grav_avx512.c,
 * nbody_grav_asimd.c;
 * selection: nbody_grav_simd.c. Chosen with --simd (nbSetCPUSimd); by
 * default the best one the build and CPU support. NBODY_CPU_SIMD (a
 * variant name, or 0 = none) is the default when --simd is not given. */
#if DOUBLEPREC && defined(__GNUC__) && defined(__x86_64__)
  #define NB_GRAV_SSE 1
  #define NB_GRAV_AVX2 1
  #define NB_GRAV_AVX512 1
#else
  #define NB_GRAV_SSE 0
  #define NB_GRAV_AVX2 0
  #define NB_GRAV_AVX512 0
#endif

/* Kernels keep a per-group table of the eps2 rows (eps2[k][lane]); with
 * more particle types than this the scalar walk is used. */
#define NB_EPS2_ROWS_MAX 16

#if DOUBLEPREC && defined(__GNUC__) && defined(__aarch64__)
  #define NB_GRAV_ASIMD 1
#else
  #define NB_GRAV_ASIMD 0
#endif

/* A group walk: acc[l] for the nl (1..width) bodies self[0..nl-1]. */
typedef void (*NBGravGroupFn)(const NBodyCtx* ctx, NBodyState* st, const NBLinTree* t,
                              const int* self, int nl, mwvector* acc);

#if NB_GRAV_AVX2
void nbGravityLinearAvx2(const NBodyCtx* ctx, NBodyState* st, const NBLinTree* t,
                         const int* self, int nl, mwvector* acc);     /* width 4 */
#endif
#if NB_GRAV_SSE
void nbGravityLinearSse(const NBodyCtx* ctx, NBodyState* st, const NBLinTree* t,
                        const int* self, int nl, mwvector* acc);      /* width 2 */
#endif
#if NB_GRAV_AVX512
void nbGravityLinearAvx512(const NBodyCtx* ctx, NBodyState* st, const NBLinTree* t,
                           const int* self, int nl, mwvector* acc);   /* width 8 */
#endif
#if NB_GRAV_ASIMD
void nbGravityLinearAsimd(const NBodyCtx* ctx, NBodyState* st, const NBLinTree* t,
                          const int* self, int nl, mwvector* acc);    /* width 4 */
#endif

/* Group walk and width for the selected SIMD variant; NULL = scalar
 * (nbGravityLinear). Resolves --simd / NBODY_CPU_SIMD on first use. */
NBGravGroupFn nbGravGroupFn(int* width);

#ifdef __cplusplus
}
#endif

#endif /* _NBODY_GRAV_SIMD_H_ */
