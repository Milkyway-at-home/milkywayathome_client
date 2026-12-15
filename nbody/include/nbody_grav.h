/*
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

#ifndef _NBODY_GRAV_H_
#define _NBODY_GRAV_H_

#include "nbody_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* compute force on all the bodies */
NBodyStatus nbGravMap(const NBodyCtx* ctx, NBodyState* st);

/* SIMD variant of the CPU tree walk: "auto" (or NULL), "none", "avx2",
 * "avx512" or "asimd". Returns nonzero for an unknown name. A variant
 * this build or CPU can't run falls back to auto, with a warning. */
int nbSetCPUSimd(const char* name);

#ifdef __cplusplus
}
#endif

#endif /* _NBODY_GRAV_H_ */

