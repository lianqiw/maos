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
#include "recon_utils.h"
#include "moao.h"
#include "ahst.h"
#include "plot_utils.h"
#if USE_CUDA
#include "../cuda/gpu.h"
#endif
/**
   \file maos/moao.h
   Routings to setup moao and carry out moao DM fitting.
*/

/**
   Free moao_t

   @param[in,out] recon Reconstructor. recon->moao is freed and set to NULL.
   @param[in] parms Simulation parameters.
*/
void free_recon_moao(recon_t* recon, const parms_t* parms){
	if(!recon||!recon->moao) return;
	for(int imoao=0; imoao<parms->nmoao; imoao++){
		if(!parms->moao[imoao].used) continue;
		cellfree(recon->moao[imoao].aloc);
		cellfree(recon->moao[imoao].amap);
		cellfree(recon->moao[imoao].aimcc);
		moaofit_free(recon->moao[imoao].fit);
		lcellfree(recon->moao[imoao].actstuck);
		lcellfree(recon->moao[imoao].actfloat);
	}
	free(recon->moao);
	recon->moao=NULL;
}
/**
   Prepare the propagation H matrix for MOAO and compute the reconstructor. We
   only need a reconstructor for every different MOAO type.

   @param[in,out] recon Reconstructor. recon->moao is allocated and set up.
   @param[in] parms Simulation parameters.
*/
void setup_recon_moao(recon_t* recon, const parms_t* parms){
	const int nmoao=parms->nmoao;
	if(nmoao==0) return;
	if(parms->recon.alg!=RECON_MVR){
		error("Moao only works in recon.alg=0 mode MVR\n");
	}
	if(recon->moao){
		free_recon_moao(recon, parms);
	}
	recon->moao=mycalloc(nmoao, moao_t);
	for(int imoao=0; imoao<nmoao; imoao++){
		if(!parms->moao[imoao].used) continue;
		real dxr=parms->moao[imoao].dx;
		real dyr=dxr*parms->moao[imoao].ar;
		map_t* map=0;
		real offset=((int)round(parms->moao[imoao].order)%2)*0.5;
		real guard=parms->moao[imoao].guard*MAX(dxr, dyr);
		map_metapupil(&map, 0, 0, parms->dirs, parms->aper.d, 0, dxr, dyr, offset, guard, 0, 0, 0, parms->fit.square);
		recon->moao[imoao].aloc=loccellnew(1, 1);
		P(recon->moao[imoao].aloc,0)=loc_from_map(map, 0);
		P(recon->moao[imoao].aloc,0)->iac=parms->moao[imoao].iac;
		mapfree(map);
		loc_create_map_npad(P(recon->moao[imoao].aloc,0), parms->fit.square?0:1, 0, 0);
		recon->moao[imoao].amap=mapcellnew(1, 1);
		P(recon->moao[imoao].amap,0)=mapref(P(recon->moao[imoao].aloc,0)->map);
		P(recon->moao[imoao].amap,0)->iac=parms->moao[imoao].iac;
		recon->moao[imoao].aimcc=loc_mcc_ptt(P(recon->moao[imoao].aloc,0), NULL);
		dinvspd_inplace(recon->moao[imoao].aimcc);
		if(parms->moao[imoao].actstuck){
			recon->moao[imoao].actstuck=lcellnew(1, 1);
			P(recon->moao[imoao].actstuck,0)=loc_coord2ind(P(recon->moao[imoao].aloc,0), parms->moao[imoao].actstuck);
		}
		if(parms->moao[imoao].actfloat){
			recon->moao[imoao].actfloat=lcellnew(1, 1);
			P(recon->moao[imoao].actfloat,0)=loc_coord2ind(P(recon->moao[imoao].aloc,0), parms->moao[imoao].actfloat);
		}
		recon->moao[imoao].fit=moaofit_new(ADDR((moaofit_cfg_t){
			.aloc=recon->moao[imoao].aloc,
			.floc=recon->floc,
			.W0=recon->W0,
			.W1=recon->W1,
			.actstuck=recon->moao[imoao].actstuck,
			.actfloat=recon->moao[imoao].actfloat,
			.D=parms->aper.d,
			.lrt_ptt=parms->moao[imoao].lrt_ptt,
			.slave=parms->moao[imoao].actslave,
			.stuck_fit=parms->dbg.recon_stuck,
			.maxit=parms->fit.maxit,
			.cgwarm=parms->fit.cgwarm,
			.stroke=parms->moao[imoao].stroke}));
		if(parms->save.setup){
			writebin(recon->moao[imoao].aloc, "moao%d_aloc", imoao);
			writebin(recon->moao[imoao].fit->HA, "moao%d_HA", imoao);
			writebin(recon->moao[imoao].fit->NW, "moao%d_NW", imoao);
			writebin(recon->moao[imoao].fit->actslave, "moao%d_actslave", imoao);
		}
		if(parms->plot.setup){
			plot_loc("FoV", parms, 0, 0, P(recon->moao[imoao].aloc,0), 0, "moao_aloc");
		}
	}/*imoao */
}

/**
   The OPD on floc to fit with a MOAO DM in a direction: the tomography output
   minus the correction of the common path DMs. Be careful which time step the
   dmcommon is. The DM common should use the commands on the step that you are
   going to apply the MOAO command for. That is the integrator output after
   this computation.

   @param[in] recon Reconstructor.
   @param[in] parms Simulation parameters.
   @param[in] thetax Direction along x (radian).
   @param[in] thetay Direction along y (radian).
   @param[in] hs Guide star or science source height (m).
   @param[in] opdr Tomography output on the reconstruction grid.
   @param[in] dmcommon Commands of the common path DMs.
   @return The OPD on floc.
*/
static dmat* moao_opd(const recon_t* recon, const parms_t* parms, real thetax, real thetay, real hs,
	const dcell* opdr, const dcell* dmcommon){
	dmat* xp=dnew(recon->floc->nloc, 1);
	for(int ipsr=0; ipsr<recon->npsr; ipsr++){
		propdata_t propdata={.phiin=P(P(opdr,ipsr)), .locout=recon->floc, .phiout=P(xp), .alpha=1, .hs=hs,
				.thetax=thetax, .thetay=thetay};
		if(parms->tomo.square){
			propdata.mapin=P(recon->xmap,ipsr);
		} else{
			propdata.locin=P(recon->xloc,ipsr);
		}
		prop(&propdata);
	}
	for(int idm=0; idm<parms->ndm; idm++){
		prop(ADDR((propdata_t){.locin=P(recon->aloc,idm), .phiin=P(P(dmcommon,idm)),
			.locout=recon->floc, .phiout=P(xp), .alpha=-1, .hs=hs,
			.thetax=thetax, .thetay=thetay}));
	}
	return xp;
}
/**
   moao_recon happens after the common DM fitting and its integrator output
   to take into account the delay in DM commands. there is no close loop
   filtering in MOAO DM commands, but there is still a time delay of 2
   cycles.

   @param[in,out] simu Simulation data. The MOAO DM commands are updated.
*/

void moao_recon(sim_t* simu){
	const parms_t* parms=simu->parms;
	const recon_t* recon=simu->recon;
	const int nwfs=parms->nwfs;
	const int nevl=parms->evl.nevl;
	dcell* dmcommon=NULL;
	if(1){/*Take High order fitting result */
		if(parms->recon.modal){
			/*dmcommon=dcellnew(parms->ndm, 1);
			for(int idm=0; idm<parms->ndm; idm++){
				dcellmm(&P(dmcommon, idm), P(recon->amod, idm), P(simu->dmrecon,idm), "nn", 1);
			}*/
			dcellmm(&dmcommon, recon->amod, simu->dmrecon, "nn", 1);
		}else{
			dcellcp(&dmcommon, simu->dmrecon);
		}
	} else{/*Take integrator output, remove NGS modes if any. */
		if(parms->sim.closeloop){
			if(parms->sim.fuseint){
				dcellcp(&dmcommon, P(simu->dmint->mintc,0));
				if(parms->recon.split==SPLIT_AHST){
					ngsmod_remove(simu, dmcommon);
				}
			} else{
				dcellcp(&dmcommon, P(simu->dmint->mintc,0));
			}
		} else{
			dcellcp(&dmcommon, simu->dmerr);
		}
	}
	int iy=parms->sim.closeloop?1:0;
	if(simu->dm_wfs){/*There is MOAO DM for WFS */
		for(int iwfs=0; iwfs<nwfs; iwfs++){
			int ipowfs=parms->wfs[iwfs].powfs;
			int imoao=parms->powfs[ipowfs].moao;
			if(imoao<0) continue;
			real hs=parms->wfs[iwfs].hs;
			dmat* opd=moao_opd(recon, parms, parms->wfs[iwfs].thetax, parms->wfs[iwfs].thetay,
				hs, simu->opdr, dmcommon);
			int nclip=moaofit_solve(&P(simu->dm_wfs,iwfs,iy), recon->moao[imoao].fit, opd);
			dfree(opd);
				/*if(parms->recon.split){//remove the tip/tilt form MEMS DM
				  real ptt[3]={0,0,0};
				  loc_t *aloc=recon->moao[imoao].aloc;
				  dmat *aimcc=recon->moao[imoao].aimcc;
				  loc_calc_ptt(NULL, ptt, aloc, 0, aimcc, NULL, P(P(dmmoao,0)));
				  loc_sub_ptt(P(P(dmmoao,0)), ptt, aloc);
				  }*/
			if(nclip>0){
				dbg("wfs %d: %d actuators clipped\n", iwfs, nclip);
			}
			/*if(parms->plot.run){
				draw_opd("MOAO WFS RHS", recon->floc, P(rhsout,0),
					(plot_opts_t){.zlim=parms->plot.opdmax, .title="MOAO for WFS", .xlabel="x (m)", .ylabel="y(m)"}, "Wfs rhs %d", iwfs);
				draw_opd("MOAO WFS", P(recon->moao[imoao].aloc,0), P(dmmoao,0),
					(plot_opts_t){.zlim=parms->plot.opdmax, .title="MOAO for WFS", .xlabel="x (m)", .ylabel="y(m)"}, "Wfs %d", iwfs);
			}*/
			if(parms->save.dm){
				zfarr_push(simu->save->dm_wfs[iwfs], simu->wfsisim, P(simu->dm_wfs,iwfs,iy));
			}
		}/*if wfs */
	}
	if(simu->dm_evl){/*There is MOAO DM for Science */
		int imoao=parms->evl.moao;
		for(int ievl=0; ievl<nevl; ievl++){
			dmat* opd=moao_opd(recon, parms, P(parms->evl.thetax,ievl), P(parms->evl.thetay,ievl),
				INFINITY, simu->opdr, dmcommon);
			int nclip=moaofit_solve(&P(simu->dm_evl,ievl,iy), recon->moao[imoao].fit, opd);
			dfree(opd);
			/*if(parms->recon.split){//remove the tip/tilt form MEMS DM
			  real ptt[3]={0,0,0};
			  loc_t *aloc=recon->moao[imoao].aloc;
			  dmat *aimcc=recon->moao[imoao].aimcc;
			  loc_calc_ptt(NULL, ptt, aloc, 0, aimcc, NULL, P(P(dmmoao,0)));
			  loc_sub_ptt(P(P(dmmoao,0)), ptt, aloc);
			  }*/
			if(nclip>0){
				dbg("evl %d: %d actuators clipped\n", ievl, nclip);
			}
			/*if(parms->plot.run){
				draw_opd("MOAO EVL RHS", recon->floc, P(rhsout,0),
					(plot_opts_t){.zlim=parms->plot.opdmax, .title="MOAO for WFS", .xlabel="x (m)", .ylabel="y(m)"}, "Evl %d", ievl);
				draw_opd("DM MOAO EVL", P(recon->moao[imoao].aloc,0), P(dmmoao,0),
					(plot_opts_t){.zlim=parms->plot.opdmax, .title="MOAO for EVL", .xlabel="x (m)", .ylabel="y(m)"}, "Evl %d", ievl);
			}*/
			if(parms->save.dm){
				zfarr_push(simu->save->dm_evl[ievl], simu->perfisim, P(simu->dm_evl,ievl,iy));
			}
		}/*ievl */
	}
	dcellfree(dmcommon);
}
