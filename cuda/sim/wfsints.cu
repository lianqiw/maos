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
#define TIMING 0

#include <curand_kernel.h>
#include "../math/cumath.h"
#include "accphi.h"
#include "wfs.h"
#include "cudata.h"
#if !USE_CPP
extern "C"
{
#endif
#include "../../maos/utils.h"
#include "../../maos/sim_utils.h"
#if !USE_CPP
}
#endif
/**
   Do physical wfs images in GPU. please check wfsints() in CPU code for comments.

   stream is no longer an input parameter, as the FFT plan depends on it.

   @param[in,out] simu Simulation data. LLT related states (e.g., fsmreal) may be updated.
   @param[in] phiout OPD of the WFS in device memory.
   @param[in] gradref Geometric gradients, used to remove tip/tilt for pistat.
   @param[in] iwfs WFS index.
   @param[in] isim Simulation step index.
*/
void wfsints(sim_t* simu, Real* phiout, curmat& gradref, int iwfs, int isim){
	//TIC;tic;
	Array<cupowfs_t>& cupowfs=cudata->powfs;
	Array<cuwfs_t>& cuwfs=cuglobal->wfs;
	stream_t& stream=cuwfs[iwfs].stream;
	const parms_t* parms=simu->parms;
	const powfs_t* powfs=simu->powfs;
	const int ipowfs=parms->wfs[iwfs].powfs;
	const int wfsind=parms->powfs[ipowfs].wfsind->p[iwfs];
	const Real hs=parms->wfs[iwfs].hs;
	cushwfs_t* shwfs=cuwfs[iwfs].shwfs;
	curcell& ints=cuwfs[iwfs].ints;
	curcell pistatout;
	if(parms->powfs[ipowfs].pistatout&&isim>=parms->powfs[ipowfs].pistatstart){
		pistatout=cuwfs[iwfs].pistatout;
	}
	cuccell wvfout;
	if(parms->powfs[ipowfs].psfout){
		wvfout=cuwfs[iwfs].wvfout;
	}
	curmat lltopd;
	real etf2wt=0;
	if(powfs[ipowfs].lgs&&powfs[ipowfs].lgs->llt){
		int nlx=powfs[ipowfs].lgs->llt->pts->nxsa;
		lltopd=cuwfs[iwfs].lltopd;
		if(cuwfs[iwfs].lltncpa){
			Copy(lltopd, cuwfs[iwfs].lltncpa, stream);
		} else{
			cuzero(lltopd, stream);
		}
		const int illt=parms->powfs[ipowfs].llt->i->p[wfsind];
		/*The uplink beam is launched from (ox, oy) toward the guide star. At
		  layer height ht it is centered at ht*thetax+(1-ht/hs)*ox, which is
		  what atm2loc computes when ox is passed as the misregistration (scaled
		  by 1-ht/hs). This matches the CPU code in wfsgrad.c. llt->misreg is a
		  pupil centering error of the launch amplitude only.*/
		atm2loc(lltopd, cupowfs[ipowfs].llt.loc,
			hs, 0, parms->wfs[iwfs].thetax, parms->wfs[iwfs].thetay,
			parms->powfs[ipowfs].llt->ox->p[illt],
			parms->powfs[ipowfs].llt->oy->p[illt],
			parms->sim.dt, isim, 1, stream);
		
		real ttx=0, tty=0;
		if(parms->powfs[ipowfs].idealfsm){
			/*remove tip/tilt completely. Same as CPU.*/
			Real* lltg=cuwfs[iwfs].lltg;
			lltg[0]=lltg[1]=0;
			cuztilt(lltg, lltopd, 1,
				cupowfs[ipowfs].llt.pts.Dxsa(),
				cupowfs[ipowfs].llt.pts.Nxsa(), cuwfs[iwfs].lltimcc,
				cupowfs[ipowfs].llt.pts(), cuwfs[iwfs].lltamp, 1.f, stream);
			CUDA_SYNC_STREAM;
			ttx=simu->fsmreal->p[iwfs]->p[0]=-lltg[0];
			tty=simu->fsmreal->p[iwfs]->p[1]=-lltg[1];
		}else{/*uplink jitter and correction*/
			wfsgrad_llt_tt(&ttx, &tty, simu, iwfs, isim);
		}
		if(ttx!=0||tty!=0){
			/* add tip/tilt to opd  */
			const real dx=powfs[ipowfs].lgs->llt->pts->dx;
			const real ox=powfs[ipowfs].lgs->llt->pts->origx[0];
			const real oy=powfs[ipowfs].lgs->llt->pts->origy[0];
			add_tilt_do<<<1, dim3(16, 16), 0, stream>>>(lltopd, nlx, nlx, ox, oy, dx, ttx, tty);
		}
		if(parms->save.wfsopd->p[iwfs]){
			zfarr_push_scale(simu->save->wfslltopd[iwfs], isim, lltopd, 1, stream);
		}
		if(shwfs->dtf&&shwfs->dtf[0].etf[1].etf){//dtf only exists with physical optics (not for pistatout or psfout alone)
			etf2wt=sim_etf2wt(simu, ipowfs, isim);
		}
	}/*if has llt */
	shwfs->ints(ints, phiout, lltopd?&lltopd:NULL, etf2wt, parms->wfs[iwfs].sigsim, parms->wfs[iwfs].wvlwts,
		&wvfout, &pistatout, &gradref, parms->sim.skysim);

	if(parms->powfs[ipowfs].psfout){
		zfarr_push_scale(simu->save->wfspsfout[iwfs], isim, wvfout, 1, stream);
	}
}
