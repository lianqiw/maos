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
#include "../sim/accphi.h"
#include "../sim/cudata.h"
#include "../lib/moao.h"
#include "recon.h"
#include "../lib/pcg.h"
//#include "perf.h"


/**
   Embed DM commands defined on actuator locations to a 2-d grid using
   loc->map and copy to GPU.

   @param[out] dmgpu GPU array of nx*ny, already allocated.
   @param[in] dmcpu DM commands on CPU, a column vector.
   @param[in] loc Actuator locations with map built.
   @param[in] nx Grid size along x.
   @param[in] ny Grid size along y.
*/
static void gpu_dm2gpu_embed(curmat& dmgpu, dmat* dmcpu, loc_t* loc, int nx, int ny){
	assert(dmcpu->ny==1);
	Real* pout=(Real*)calloc(nx*ny, sizeof(Real));
	map_t* map=loc->map;
	real* pin=dmcpu->p-1;
	for(long i=0; i<map->nx*map->ny; i++){
		long iphi=labs((long)map->p[i]);//negative: ghost point takes the neighbor's value, as in prop() and loc_embed().
		if(iphi){
			pout[i]=pin[iphi];
		}
	}
	DO(cudaMemcpy(dmgpu(), pout, nx*ny*sizeof(Real), H2D));
	free(pout);
}

/**
   Copy MOAO DM commands (simu->dm_wfs, simu->dm_evl) from CPU to GPU
   (cudata->dm_wfs, cudata->dm_evl) when MOAO is reconstructed in CPU.

   @param[in] simu Simulation data.
*/
void gpu_moao_2gpu(sim_t* simu){
	const parms_t* parms=simu->parms;
	const recon_t* recon=simu->recon;
	if(parms->gpu.moao){
		error("Invalid use\n");
	}
	const int nwfs=parms->nwfs;
	const int nevl=parms->evl.nevl;
	if(parms->gpu.wfs&&simu->dm_wfs){
		for(int iwfs=0; iwfs<nwfs; iwfs++){
			int ipowfs=parms->wfs[iwfs].powfs;
			int imoao=parms->powfs[ipowfs].moao;
			if(imoao<0) continue;
			moao_t* moao=recon->moao+imoao;
			gpu_set(cuglobal->wfsgpu[iwfs]);
			if(!cudata->dm_wfs){
				cudata->dm_wfs=Array<cumapcell>(nwfs, 1);
			}
			if(!cudata->dm_wfs[iwfs]){
				cudata->dm_wfs[iwfs]=cumapcell(1, 1);
				cudata->dm_wfs[iwfs][0]=(recon->moao[imoao].amap->p[0]);
			}
			if(parms->fit.square){
				cp2gpu(cudata->dm_wfs[iwfs][0], simu->dm_wfs->p[iwfs]);
			} else{
				gpu_dm2gpu_embed(cudata->dm_wfs[iwfs][0], simu->dm_wfs->p[iwfs],
					moao->aloc->p[0], moao->amap->p[0]->nx, moao->amap->p[0]->ny);
			}
		}
	}
	if(parms->gpu.evl&&simu->dm_evl){
		int imoao=parms->evl.moao;
		moao_t* moao=recon->moao+imoao;
		for(int ievl=0; ievl<nevl; ievl++){
			gpu_set(cuglobal->evlgpu[ievl]);
			if(!cudata->dm_evl){
				cudata->dm_evl=Array<cumapcell>(nevl, 1);
			}
			if(!cudata->dm_evl[ievl]){
				cudata->dm_evl[ievl]=cumapcell(1, 1);
				cudata->dm_evl[ievl][0]=(moao->amap->p[0]);
			}
			if(parms->fit.square){
				cp2gpu(cudata->dm_evl[ievl][0], simu->dm_evl->p[ievl]);
			} else{
				gpu_dm2gpu_embed(cudata->dm_evl[ievl][0], simu->dm_evl->p[ievl],
					moao->aloc->p[0], moao->amap->p[0]->nx, moao->amap->p[0]->ny);
			}
		}
	}
}

