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

#ifndef _NBODY_TREE_H_
#define _NBODY_TREE_H_

#include "nbody_types.h"

#ifdef __cplusplus
extern "C" {
#endif

NBodyStatus nbMakeTree(const NBodyCtx*, NBodyState*);    /* construct tree structure */
NBodyStatus nbSidmNeighbors(const NBodyCtx*, NBodyState*); /* neighbor search on the pre-step positions */
mwbool nbSidmJeansEdgeWarned(void); /* TRUE once a particle has used the Jeans grid beyond its edge */

/* SIDM halo channel pieces, exposed for the tests. */
mwvector nbSidmDrawHaloVelocity(dsfmt_t* prng, mwvector pos, real sigmaR, real sigmaT);
real nbSidmHaloKick(Body* p, dsfmt_t* prng, mwvector u);

#if 0
void registerFindRCrit(lua_State* luaSt);
#endif


#ifdef __cplusplus
}
#endif

#endif /* _NBODY_TREE_H_ */

