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
#include "recon.h"
#include "recon_utils.h"
/**
   \file recon_fit.c

   Contains routines that setup the DM fitting (dmfit_t of aos/dmfit.h) for reconstruction and WFS aliasing.

*/
/**
   Trace the atmosphere to floc in each fitting direction at time step isim.

   @param[in,out] opd The OPD on floc of each direction. Accumulated.
   @param[in] fit The DM fitting.
   @param[in] isim The time step.
*/
static void fit_opd_atm(dcell *opd, const dmfit_t *fit, int isim){
	const parms_t* parms=global->parms;
	sim_t* simu=global->simu;
	const int nfit=(int)NX(fit->cfg.thetax);
	const real atmscale=(simu->atmscale&&!parms->atm.dtrat)?P(simu->atmscale, isim):1;
	for(int ifit=0; ifit<nfit; ifit++){
		real hs=P(fit->cfg.hs, ifit);
		for(int ips=0; ips<parms->atm.nps; ips++){
			map_t *atmi=P(simu->atm, ips);
			real wt=1, vx=atmi->vx, vy=atmi->vy;
			if(parms->atm.dtrat>0){//movie: interpolate between frames
				atmi=P(simu->atm, atm_interp(&wt, ips, isim, parms->atm.dtrat, (int)NX(simu->atm), parms->atm.interp));
				vx=0; vy=0;
			}
			prop(ADDR((propdata_t){.mapin=atmi, .locout=fit->cfg.floc, .phiout=P(P(opd, ifit)),
				.alpha=atmscale*wt, .hs=hs, .thetax=P(fit->cfg.thetax, ifit), .thetay=P(fit->cfg.thetay, ifit),
				.shiftx=-vx*isim*parms->sim.dt, .shifty=-vy*isim*parms->sim.dt, .wrap=1}));
		}
		//No need to utilize ncpa.surf or ncpa.tsurf if ncpa.calib=1
	}
}
/**
   dmfit_t.opd_fun of the reconstruction (ideal tomography): the atmosphere at the reconstruction time step.
*/
static void fit_opd_atm_recon(dcell *opd, const dmfit_t *fit){
	fit_opd_atm(opd, fit, global->simu->reconisim);
}
/**
   dmfit_t.opd_fun of the WFS (aliasing): the atmosphere at the WFS time step.
*/
static void fit_opd_atm_wfs(dcell *opd, const dmfit_t *fit){
	fit_opd_atm(opd, fit, global->simu->wfsisim);
}
/**
   Set the options of the DM fitting from parms->fit.

   @param[out] cfg The input of the DM fitting.
   @param[in] parms The parameter struct.
*/
static void fit_set_opts(dmfit_cfg_t *cfg, const parms_t *parms){
	cfg->alg=parms->fit.alg;
	cfg->bgs=parms->fit.bgs;
	cfg->maxit=parms->fit.maxit;
	cfg->cgwarm=parms->fit.cgwarm;
	cfg->assemble=parms->fit.assemble;
	cfg->tikcr=parms->fit.tikcr;
	cfg->svdthres=parms->fit.svdthres;
	cfg->lrt_piston=parms->fit.lrt_piston;
	cfg->lrt_tt=parms->fit.lrt_tt;
	cfg->slave=parms->fit.actslave;
	cfg->extrap=parms->fit.actextrap;
	cfg->actthres=parms->fit.actthres;
	cfg->exclude_stuck=parms->dbg.recon_stuck;
}
/**
   Setup DM fitting parameters

   @param[in,out] recon The reconstruction struct. recon->fit is allocated and set.
   @param[in] parms The parameter struct.
*/
void setup_recon_fit(recon_t* recon, const parms_t* parms){
	dmfit_cfg_t cfg={
		//With ideal tomography, the OPD is traced from the atmosphere (opd_fun) instead of xloc.
		.xloc=parms->sim.idealtomo?NULL:recon->xloc,
		.floc=recon->floc,
		.aloc=recon->aloc,
		.amod=recon->amod,
		.W0=recon->W0,
		.W1=recon->W1,
		.thetax=parms->fit.thetax,
		.thetay=parms->fit.thetay,
		.wt=parms->fit.wt,
		.hs=parms->fit.hs,
		.actstuck=recon->actstuck,
		.actfloat=recon->actfloat,
		.modal=parms->recon.modal,
	};
	fit_set_opts(&cfg, parms);
	dmfit_t* fit=recon->fit=dmfit_alloc(&cfg);
	fit->misreg=parms->recon.distortion_dm2sci;
	fit->opd_fun=fit_opd_atm_recon;
	if(parms->fit.assemble){
		if(parms->load.fit){
			if(!(zfexist("FRM")&&zfexist("FRU")&&zfexist("FRV"))){
				error("FRM, FRU, FRV (.bin) not all exist\n");
			}
			if(!(zfexist("FLM")&&zfexist("FLU")&&zfexist("FLV"))){
				error("FLM, FLU, FLV (.bin) not all exist\n");
			}
			fit->FR.M=readbin("FRM");
			fit->FR.U=dcellread("FRU");
			fit->FR.V=dcellread("FRV");
			fit->FL.M=readbin("FLM");
			fit->FL.U=dcellread("FLU");
			fit->FL.V=dcellread("FLV");

		}
	}
	dmfit_setup(fit);
	if(fit->actcpl){
		dcellfree(recon->actcpl);
		recon->actcpl=dcellref(fit->actcpl);
	}
	if(fit->actextrap) {
		dcellfree(recon->actextrap);
		recon->actextrap=dspcellref(fit->actextrap);
	}
	if(parms->save.setup>1 || parms->save.recon){
		writebin(fit->HA, "HA");
		if(fit->actcpl) writebin(fit->actcpl, "fit_actcpl");
		if(fit->actextrap) writebin(fit->actextrap, "fit_actextrap");
	}
	if(parms->save.recon){
		writebin(fit->FR.M, "FRM");
		writebin(fit->FR.V, "FRV");
		writebin(fit->FR.U, "FRU");

		writebin(fit->FL.M, "FLM");
		writebin(fit->FL.U, "FLU");
		writebin(fit->FL.V, "FLV");
		if(fit->FL.C){
		//chol_convert(fit->FL.C, 1);
			chol_save(fit->FL.C, "FLC.bin");
		}
		if(fit->FL.MI)
			writebin(fit->FL.MI, "FLMI");
		if(fit->FL.Up)
			writebin(fit->FL.Up, "FLUp");
		if(fit->FL.Vp)
			writebin(fit->FL.Vp, "FLVp");
		if(fit->FL.CB){
			for(int ib=0; ib<fit->FL.nb; ib++){
				chol_save(fit->FL.CB[ib], "FLCB_%d.bin", ib);
			}
		}
		if(fit->FL.MIB){
			writebin(fit->FL.MIB, "FLMIB");
		}
	}
	if(fit->cfg.alg!=1){
		cellfree(fit->FL.M);
		dcellfree(fit->FL.U);
		dcellfree(fit->FL.V);
	}
}
/**
   Setting fitting parameter for turbulence to WFS lenslet grid.

   @param[in,out] powfs The powfs struct array. powfs[].fit is allocated and set for high order powfs.
   @param[in] recon The reconstruction struct.
   @param[in] parms The parameter struct.
*/
void setup_powfs_fit(powfs_t* powfs, const recon_t* recon, const parms_t* parms){
	for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
		if(parms->powfs[ipowfs].lo) continue;
		int nwfs=parms->powfs[ipowfs].nwfs;
		dmfit_t** fitall=powfs[ipowfs].fit=mycalloc(nwfs, dmfit_t*);
		loc_t* wfsloc=mkannloc(parms->aper.d+parms->powfs[ipowfs].dsa*2, 0, parms->powfs[ipowfs].dsa, 0);
		wfsloc->ht=0;
		wfsloc->iac=parms->dbg.wfs_iac;//cubic spline better fits the turbulence.
		for(int jwfs=0; jwfs<nwfs; jwfs++){
			int iwfs=(int)P(parms->powfs[ipowfs].wfs,jwfs);
			dmat *thetax=dnew(1, 1); P(thetax,0)=parms->wfs[iwfs].thetax;
			dmat *thetay=dnew(1, 1); P(thetay,0)=parms->wfs[iwfs].thetay;
			if(jwfs==0){
				dmfit_cfg_t cfg={0};
				fit_set_opts(&cfg, parms);
				cfg.alg=0;
				cfg.assemble=0;
				cfg.wt=dnew(1, 1); P(cfg.wt,0)=1;
				cfg.hs=dnew(1, 1); P(cfg.hs,0)=parms->wfs[iwfs].hs;
				cfg.aloc=loccellnew(1, 1); P(cfg.aloc,0)=locref(wfsloc);
				cfg.floc=locref(recon->floc);
				cfg.W0=recon->W0;
				cfg.W1=recon->W1;
				cfg.thetax=thetax;
				cfg.thetay=thetay;
				dmfit_t* fit=fitall[0]=dmfit_alloc(&cfg);
				fit->opd_fun=fit_opd_atm_wfs;
				dmfit_setup(fit);
				if(fit->cfg.alg!=1){
					cellfree(fit->FL.M);
					dcellfree(fit->FL.U);
					dcellfree(fit->FL.V);
				}
			} else{//share the output of the first WFS, with its own direction.
				dmfit_t* fit=fitall[jwfs]=mycalloc(1, dmfit_t);
				memcpy(fit, fitall[0], sizeof(dmfit_t));
				fit->isref=1;
				fit->FR.Mdata=fit;
				fit->FL.Mdata=fit;
				fit->cfg.thetax=thetax;
				fit->cfg.thetay=thetay;
			}
		}
		locfree(wfsloc);
	}
}
/**
   Free the DM fitting of the WFS (setup_powfs_fit()), including the input it owns.

   @param[in,out] powfs The powfs struct array. powfs[].fit is freed.
   @param[in] parms The parameter struct.
*/
void free_powfs_fit(powfs_t* powfs, const parms_t* parms){
	for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
		dmfit_t** fitall=powfs[ipowfs].fit;
		if(!fitall) continue;
		for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
			dmfit_t* fit=fitall[jwfs];
			if(!fit) continue;
			dfree(fit->cfg.thetax);
			dfree(fit->cfg.thetay);
			if(!fit->isref){
				dfree(fit->cfg.wt);
				dfree(fit->cfg.hs);
				cellfree(fit->cfg.aloc);
				locfree(fit->cfg.floc);
			}
		}
		//free the ones sharing the output first.
		for(int jwfs=parms->powfs[ipowfs].nwfs-1; jwfs>=0; jwfs--){
			dmfit_free(fitall[jwfs]);
		}
		free(fitall);
		powfs[ipowfs].fit=NULL;
	}
}
