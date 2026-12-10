/*
  Copyright 2009-2026 Lianqi Wang

  This file is part of Multithreaded Adaptive Optics Simulator (MAOS).

  MAOS is free software: you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software
  Foundation, either version 3 of the License, or (at your option) any later
  version.

  MAOS is distributed in the hope that it will be useful, but WITHOUT ANY
  WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
  A PARTICULAR PURPOSE.  See the GNU General Public License for more details.

  You should have received a copy of the GNU General Public License along with
  MAOS.  If not, see <http://www.gnu.org/licenses/>.
*/
#include "dmclip.h"

/**
   Clip the commands to the stroke of the actuators.

   @param[in,out] cmd The commands of the actuators, nact*1.
   @param[in] stroke The stroke: 1x1 for [-stroke, stroke] of all the actuators
   (no limit if not positive), or nact*2 for [low, high] of each actuator.
   @return The number of actuators clipped.
*/
long dmclip_stroke(dmat *cmd, const dmat *stroke){
	if(!cmd||!stroke) return 0;
	const long nact=PN(cmd);
	long nclip=0;
	if(NX(stroke)==1&&NY(stroke)==1){
		if(P(stroke, 0)>0){
			nclip=dclip(cmd, -P(stroke, 0), P(stroke, 0));
		}
	} else if(NX(stroke)==nact&&NY(stroke)==2){
		real *pcmd=P(cmd);
		const real *plow=P(stroke);
		const real *phigh=plow+nact;
		for(long iact=0; iact<nact; iact++){
			if(pcmd[iact]<plow[iact]){
				pcmd[iact]=plow[iact];
				nclip++;
			} else if(pcmd[iact]>phigh[iact]){
				pcmd[iact]=phigh[iact];
				nclip++;
			}
		}
	} else{
		error("stroke is %ldx%ld, but should be 1x1 or %ldx2.\n", NX(stroke), NY(stroke), nact);
	}
	return nclip;
}
/**
   Limit the difference between two neighboring actuators to thres. A stuck
   actuator is not moved, so nothing is done if both are stuck.

   @param[in,out] x1 Command of the first actuator.
   @param[in,out] x2 Command of the second actuator.
   @param[in] thres Maximum allowed difference.
   @param[in] stuck1 Whether the first actuator is stuck.
   @param[in] stuck2 Whether the second actuator is stuck.
   @return 1 if the commands are modified, 0 otherwise.
*/
static inline int limit_diff(real *x1, real *x2, real thres, long stuck1, long stuck2){
	real diff=*x2-*x1;
	if(fabs(diff)>thres && !(stuck1 && stuck2)){
		real ratio=signbit(diff)?-.49999:.49999;
		if(stuck1){
			*x2=*x1+thres*ratio*2;
		} else if(stuck2){
			*x1=*x2-thres*ratio*2;
		} else{
			real mean=0.5*(*x1+*x2);
			*x1=mean-thres*ratio;
			*x2=mean+thres*ratio;
		}
		return 1;
	}
	return 0;
}
/**
   Limit the difference between neighboring actuators of a square grid to
   iastroke, and between diagonal neighbors to sqrt(2)*iastroke, by moving each
   pair over the limit symmetrically (stuck actuators are not moved; a pair of
   stuck actuators is left as is). Both the (ix+1, iy+1) and (ix+1, iy-1)
   diagonals are checked. As fixing one pair may break another, it is repeated
   until no pair is over the limit, up to 100 times.

   @param[in,out] cmd The commands of the actuators, nact*1.
   @param[in] aloc The actuator grid. Its map is created if not yet.
   @param[in] iastroke The maximum difference between neighboring actuators.
   @param[in] stuck Nonzero for stuck actuators, nact*1. May be NULL.
   @return The number of (fixable) pairs over the limit at the start. A warning is
   printed if some are still over the limit after 100 iterations.
*/
long dmclip_ia(dmat *cmd, const loc_t *aloc, real iastroke, const lmat *stuck){
	if(!cmd||!aloc) return 0;
	if(PN(cmd)!=aloc->nloc){
		error("cmd has %ld elements, but aloc has %ld actuators.\n", PN(cmd), aloc->nloc);
	}
	if(stuck&&PN(stuck)!=aloc->nloc){
		error("stuck has %ld elements, but aloc has %ld actuators.\n", PN(stuck), aloc->nloc);
	}
	if(!aloc->map){
		loc_create_map(aloc);
	}
	const map_t *map=aloc->map;
	const real iastroked=iastroke*1.414;//for diagonal separation.
	real *pcmd=P(cmd);
	//map values are 1+index of the actuator.
	const long *pstuck=stuck?P(stuck)-1:NULL;
	real *pc=pcmd-1;
	long count0=0, count=0;
	int trials=0;
	do{
		count=0;
		for(long iy=0; iy<NY(map); iy++){
			for(long ix=0; ix<NX(map); ix++){
				long iact1=(long)P(map, ix, iy);
				if(iact1>0){
					long iact2=iy+1<NY(map)?(long)P(map, ix, iy+1):0;
					if(iact2>0){
						count+=limit_diff(pc+iact1, pc+iact2, iastroke,
							pstuck?pstuck[iact1]:0, pstuck?pstuck[iact2]:0);
					}
					iact2=ix+1<NX(map)?(long)P(map, ix+1, iy):0;
					if(iact2>0){
						count+=limit_diff(pc+iact1, pc+iact2, iastroke,
							pstuck?pstuck[iact1]:0, pstuck?pstuck[iact2]:0);
					}
					iact2=(ix+1<NX(map)&&iy+1<NY(map))?(long)P(map, ix+1, iy+1):0;
					if(iact2>0){
						count+=limit_diff(pc+iact1, pc+iact2, iastroked,
							pstuck?pstuck[iact1]:0, pstuck?pstuck[iact2]:0);
					}
					iact2=(ix+1<NX(map)&&iy>0)?(long)P(map, ix+1, iy-1):0;
					if(iact2>0){
						count+=limit_diff(pc+iact1, pc+iact2, iastroked,
							pstuck?pstuck[iact1]:0, pstuck?pstuck[iact2]:0);
					}
				}
			}
		}
		if(!trials) count0=count;
		trials++;
	} while(count>0&&trials<100);
	if(count>0){
		warning("%ld pairs of actuators are still over the limit after %d iterations.\n", count, trials);
	}
	return count0;
}
