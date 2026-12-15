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

/* Choice of the SIMD variant of the CPU tree walk (see nbody_grav_simd.h). */

#include "nbody_priv.h"
#include "nbody_util.h"
#include "nbody_grav_simd.h"
#include "nbody_grav.h"
#include "milkyway_util.h"

#include <string.h>
#include <stdlib.h>

typedef enum
{
    NB_SIMD_UNSET = -2,  /* not chosen yet */
    NB_SIMD_AUTO = -1,
    NB_SIMD_NONE = 0,
    NB_SIMD_SSE2,
    NB_SIMD_AVX2,
    NB_SIMD_AVX512,
    NB_SIMD_ASIMD
} NBSimdKind;

static const char* const nbSimdNames[] = { "none", "sse2", "avx2", "avx512", "asimd" };

static NBSimdKind nbSimdRequested = NB_SIMD_UNSET;   /* --simd */
static NBSimdKind nbSimdActive = NB_SIMD_UNSET;      /* resolved */

static NBSimdKind nbSimdParse(const char* name)
{
    size_t i;
    if (!name || !strcasecmp(name, "auto") || !strcmp(name, "1"))
        return NB_SIMD_AUTO;
    if (!strcmp(name, "0") || !strcasecmp(name, "scalar") || !strcasecmp(name, "off"))
        return NB_SIMD_NONE;
    if (!strcasecmp(name, "neon"))
        return NB_SIMD_ASIMD;
    if (!strcasecmp(name, "sse2"))
        return NB_SIMD_SSE2;
    for (i = 0; i < sizeof(nbSimdNames) / sizeof(nbSimdNames[0]); ++i)
    {
        if (!strcasecmp(name, nbSimdNames[i]))
            return (NBSimdKind) i;
    }
    return NB_SIMD_UNSET;
}

/* Is variant k compiled into this build? */
static int nbSimdBuilt(NBSimdKind k)
{
    switch ((int) k)
    {
        case NB_SIMD_NONE:   return 1;
        case NB_SIMD_SSE2:   return NB_GRAV_SSE2;
        case NB_SIMD_AVX2:   return NB_GRAV_AVX2;
        case NB_SIMD_AVX512: return NB_GRAV_AVX512;
        case NB_SIMD_ASIMD:  return NB_GRAV_ASIMD;
        default:             return 0;
    }
}

/* Can this build and this CPU run variant k? */
static int nbSimdSupported(NBSimdKind k)
{
    if (!nbSimdBuilt(k))
        return 0;
  #if NB_GRAV_AVX2 || NB_GRAV_AVX512 || NB_GRAV_SSE2
    __builtin_cpu_init();
    switch ((int) k)
    {
        case NB_SIMD_SSE2:
            return 1;   /* SSE2 is part of the x86-64 baseline */
        case NB_SIMD_AVX2:
            return __builtin_cpu_supports("avx2");
        case NB_SIMD_AVX512:
            return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512vl");
        default:
            break;
    }
  #endif
    return 1;   /* none; asimd is baseline on AArch64 */
}

/* Best supported variant. */
static NBSimdKind nbSimdAuto(void)
{
    if (nbSimdSupported(NB_SIMD_AVX512))
        return NB_SIMD_AVX512;
    if (nbSimdSupported(NB_SIMD_AVX2))
        return NB_SIMD_AVX2;
    if (nbSimdSupported(NB_SIMD_SSE2))
        return NB_SIMD_SSE2;
    if (nbSimdSupported(NB_SIMD_ASIMD))
        return NB_SIMD_ASIMD;
    return NB_SIMD_NONE;
}

int nbSetCPUSimd(const char* name)
{
    const NBSimdKind k = nbSimdParse(name);
    if (k == NB_SIMD_UNSET)
    {
        mw_printf("Unknown SIMD variant '%s' (use auto, none, sse2, avx2, avx512 or asimd)\n", name);
        return 1;
    }
    nbSimdRequested = k;
    nbSimdActive = NB_SIMD_UNSET;
    return 0;
}

static NBSimdKind nbSimdResolve(void)
{
    NBSimdKind k = nbSimdRequested;
    const char* source = "--simd";

    if (nbSimdActive != NB_SIMD_UNSET)
        return nbSimdActive;

    if (k == NB_SIMD_UNSET)
    {
        const char* e = getenv("NBODY_CPU_SIMD");
        k = e ? nbSimdParse(e) : NB_SIMD_AUTO;
        source = "NBODY_CPU_SIMD";
        if (k == NB_SIMD_UNSET)
        {
            mw_printf("Warning: unknown NBODY_CPU_SIMD '%s', using auto\n", e);
            k = NB_SIMD_AUTO;
        }
    }

    if (k == NB_SIMD_AUTO)
    {
        k = nbSimdAuto();
    }
    else if (!nbSimdSupported(k))
    {
        const NBSimdKind fallback = nbSimdAuto();
        mw_printf("Warning: %s %s is not supported by this %s, using %s\n",
                  source, nbSimdNames[k], nbSimdBuilt(k) ? "CPU" : "build", nbSimdNames[fallback]);
        k = fallback;
    }

    mw_printf("SIMD: %s\n", nbSimdNames[k]);
    nbSimdActive = k;
    return k;
}

/* Group walk and width for the selected SIMD variant; NULL = scalar. */
NBGravGroupFn nbGravGroupFn(int* width)
{
    switch ((int) nbSimdResolve())
    {
      #if NB_GRAV_SSE2
        case NB_SIMD_SSE2:
            *width = 2;
            return nbGravityLinearSse;
      #endif
      #if NB_GRAV_AVX2
        case NB_SIMD_AVX2:
            *width = 4;
            return nbGravityLinearAvx2;
      #endif
      #if NB_GRAV_AVX512
        case NB_SIMD_AVX512:
            *width = 8;
            return nbGravityLinearAvx512;
      #endif
      #if NB_GRAV_ASIMD
        case NB_SIMD_ASIMD:
            *width = 4;
            return nbGravityLinearAsimd;
      #endif
        default:
            *width = 1;
            return NULL;
    }
}
