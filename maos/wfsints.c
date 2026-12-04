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
#include "common.h"
#include "sim.h"
/*
   Contains wfsints() that computes physical optics WFS
   subaperture images from OPDs.  */
/**
   Compute the physical optics images of a Shack-Hartmann WFS with
   shwfs_ints() for the subapertures of a thread partition.

   @param[in,out] thread_data Thread data; data is a wfsints_t whose ints and pistatout are accumulated for
   subapertures from start to end.
   @return NULL.
*/
void* wfsints(thread_t* thread_data){
	wfsints_t* data=(wfsints_t*)thread_data->data;
	const parms_t* parms=global->parms;
	const powfs_t* powfs=global->powfs;
	const int iwfs=data->iwfs;
	const int ipowfs=parms->wfs[iwfs].powfs;
	const int wfsind=(int)P(parms->powfs[ipowfs].wfsind, iwfs);
	const llt_cfg_t* lltcfg=parms->powfs[ipowfs].llt;
	real etf2wt=0;
	if(lltcfg&&powfs[ipowfs].etfsim2){
		const int dtrat=lltcfg->coldtrat?lltcfg->coldtrat:parms->powfs[ipowfs].zoomdtrat;
		etf2wt=(real)(data->isim%dtrat)/(real)dtrat;
	}
	const shwfs_ints_cfg_t cfg={
		.pts=powfs[ipowfs].pts,
		.amp=PR(powfs[ipowfs].amp, wfsind),
		.dtf=powfs[ipowfs].dtf,
		.embfac=parms->powfs[ipowfs].embfac,
		.areascale=powfs[ipowfs].areascale,
		.etf=lltcfg?powfs[ipowfs].etfsim:NULL,
		.etf2=lltcfg?powfs[ipowfs].etfsim2:NULL,
		.etf2wt=etf2wt,
		.illt=lltcfg?(int)P(lltcfg->i, wfsind):0,
		.uplink=powfs[ipowfs].llt,
		.uplink_opd=data->lltopd,
		.opd=data->opd,
		.siglev=parms->wfs[iwfs].sigsim,
		.wvlwts=parms->wfs[iwfs].wvlwts,
		.gradref=data->gradref,
	};
	shwfs_ints(data->ints, data->psfout, data->pistatout, &cfg, thread_data->start, thread_data->end,
		data->work[thread_data->ithread]);
	return NULL;
}
