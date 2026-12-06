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
#include "plot_utils.h"
#include "powfs_utils.h"
#include "ahst.h"
#include "utils.h"
/*
   A few utility routines
*/
/**
   Return the legend label of the WFS type of a powfs.

   @param[in] parms The parameter struct.
   @param[in] ipowfs Index of the powfs.
   @return Static string of the label. Do not free.
*/
static const char *powfs_legend(const parms_t *parms, int ipowfs){
	const char *const legwfs[]={
	"LGS WFS",
	"NGS WFS",
	"PWFS",
	"TTF WFS",
	"TT WFS",
	"Other WFS",
	};
	int ilegwfs=6;
	if(parms->powfs[ipowfs].lo){
		if(parms->powfs[ipowfs].order==1){
			ilegwfs=4;
		} else{
			ilegwfs=3;
		}
	} else{
		if(parms->powfs[ipowfs].trs){
			ilegwfs=0;
		} else{
			if(parms->powfs[ipowfs].type==WFS_PY){
				ilegwfs=2;
			} else{
				ilegwfs=1;
			}
		}
	}
	return legwfs[ilegwfs];
}
/**
   Plot the loc, together with all beams.

   @param[in] fig Name of the figure.
   @param[in] parms The parameter struct.
   @param[in] show_recon 1: include WFS used for tomography and DM fitting directions. 2: include all WFS and DM fitting directions.
   @param[in] show_evl Whether to include evaluation directions.
   @param[in] loc The grid to plot.
   @param[in] ht Conjugation height (m) of loc, used to compute the beam footprints.
   @param[in] format printf style format for the tab name, followed by its arguments.
*/
void plot_loc(const char* fig, const parms_t* parms, int show_recon, int show_evl, 
	loc_t* loc, real ht, const char* format, ...){
	format2fn;
	int ncir=parms->evl.nevl+parms->fit.nfit+parms->nwfs;
	if(parms->ncpa.calib){
		ncir+= parms->ncpa.ndir;
	}
	dmat* cir=dnew(4, ncir);
	const char *legend[ncir+1];
	memset(legend, 0, sizeof(char*)*(ncir+1));
	int count=0;
	for(int ievl=0; show_evl && ievl<parms->evl.nevl; ievl++){
		real hs=P(parms->evl.hs,ievl);
		P(cir, 0, count)=ht*P(parms->evl.thetax,ievl);
		P(cir, 1, count)=ht*P(parms->evl.thetay,ievl);
		P(cir, 2, count)=parms->aper.d*0.5*(1-ht/hs);
		P(cir, 3, count)=0xFF0000;/*rgb color */
		count++;
		if(ievl==0) legend[count]="Evaluation";//after count++ because points are plotted first
	}
	for(int ifit=0; show_recon && ifit<parms->fit.nfit; ifit++){
		real hs=P(parms->fit.hs,ifit);
		P(cir, 0, count)=ht*P(parms->fit.thetax,ifit);
		P(cir, 1, count)=ht*P(parms->fit.thetay,ifit);
		P(cir, 2, count)=parms->aper.d*0.5*(1-ht/hs);
		P(cir, 3, count)=0xFF22DD;/*rgb color */
		count++;
		if(ifit==0) legend[count]="DM Fitting";
	}
	for(int idir=0; show_recon && parms->ncpa.calib && idir<parms->ncpa.ndir; idir++){
		real hs=P(parms->ncpa.hs,idir);
		P(cir, 0, count)=ht*P(parms->ncpa.thetax,idir);
		P(cir, 1, count)=ht*P(parms->ncpa.thetay,idir);
		P(cir, 2, count)=parms->aper.d*0.5*(1-ht/hs);
		P(cir, 3, count)=0x22FF00;/*rgb color */
		count++;
		if(idir==0) legend[count]="NCPA";
	}

	for(int iwfs=0; show_recon && iwfs<parms->nwfsr; iwfs++){
		int ipowfs=parms->wfsr[iwfs].powfs;
		if(show_recon==1 && parms->powfs[ipowfs].skip) continue;
		real hs=parms->wfsr[iwfs].hs;
		P(cir, 0, count)=parms->wfsr[iwfs].thetax*ht;
		P(cir, 1, count)=parms->wfsr[iwfs].thetay*ht;
		P(cir, 2, count)=parms->aper.d*0.5*(1.-ht/hs);
		if(!isinf(hs)){//LGS
			P(cir, 3, count)=0xFF8800;
		} else if(!parms->powfs[ipowfs].lo){//Hi NGS
			P(cir, 3, count)=0xFFFF00;
		} else if(parms->powfs[ipowfs].order>1){//TTF
			P(cir, 3, count)=0x0000FF;//TTF
		} else{
			P(cir, 3, count)=0x0000FF;//TT
		}
		count++;
		if(P(parms->powfs[ipowfs].wfsind,iwfs)==0){
			legend[count]=powfs_legend(parms, ipowfs);
		}
	}
	if(count>ncir){
		error("Overflow\n");
	}else if(count<ncir){
		dresize(cir, NX(cir), count);
	}
	draw(fig, (plot_data){.loc=&loc, .cir=cir},
		(plot_opts_t){.legend=legend, .title="Coordinate", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "%s", fn);
	dfree(cir);
}
/**
   ploted all the different beam directions as points.
   style is defined as follows:
   bits 1-3:the point style.
   bit  4: whether points are connected.
   bits 5-8: size
   bits 9-32:color

   The color follows RGB representation: (Since 2011-02-18)
   bits 32-25: Red. bits 24-17: Green. bits 16-9: Blue.

   @param[in] fig Name of the figure.
   @param[in] parms The parameter struct.
   @param[in] totfov Diameter (arcsec) of the total field of view to draw.
   @param[in] format printf style format for the tab name, followed by its arguments.
*/
void plot_dir(const char* fig, const parms_t* parms, real totfov, const char* format, ...){
	format2fn;
	int ncir=1;
	dmat* cir=dnew(4, ncir);
	P(cir, 0, 0)=0;
	P(cir, 1, 0)=0;
	P(cir, 2, 0)=totfov/2;
	P(cir, 3, 0)=0x000000;/*rgb color */
	int ncpa=((parms->ncpa.nsurf||parms->ncpa.ntsurf)&&parms->ncpa.calib)?1:0;
	int ngroup=2+ncpa+parms->npowfs+parms->nlgspowfs;
	const char* legend[ngroup];
	loccell* locs=(loccell*)cellnew(ngroup, 1);
	int32_t* style=mycalloc(ngroup, int32_t);
	int count=0;
	legend[count]="Evaluation";
	style[count]=(0xFF0000<<8)|(4<<4)|3; /*plus*/
	P(locs,count)=locnew(parms->evl.nevl, 0, 0);
	for(int ievl=0; ievl<parms->evl.nevl; ievl++){
		P(locs,count)->locx[ievl]=P(parms->evl.thetax,ievl)*RAD2AS;
		P(locs,count)->locy[ievl]=P(parms->evl.thetay,ievl)*RAD2AS;
	}
	count++;
	legend[count]="DM Fitting";
	style[count]=(0xFF22DD<<8)|(4<<4)|3; /*plus*/
	P(locs,count)=locnew(parms->fit.nfit, 0, 0);
	for(int ifit=0; ifit<parms->fit.nfit; ifit++){
		P(locs,count)->locx[ifit]=P(parms->fit.thetax,ifit)*RAD2AS;
		P(locs,count)->locy[ifit]=P(parms->fit.thetay,ifit)*RAD2AS;
	}
	count++;
	if(ncpa){
		legend[count]="NCPA";
		style[count]=(0x22FF00<<8)|(4<<4)|2;
		P(locs,count)=locnew( parms->ncpa.ndir, 0, 0);
		for(int ifit=0; ifit< parms->ncpa.ndir; ifit++){
			P(locs,count)->locx[ifit]=P(parms->ncpa.thetax,ifit)*RAD2AS;
			P(locs,count)->locy[ifit]=P(parms->ncpa.thetay,ifit)*RAD2AS;
		}
		count++;
	}
	for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
		legend[count]=powfs_legend(parms, ipowfs);
		P(locs,count)=locnew(parms->powfs[ipowfs].nwfs, 0, 0);
		for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
			int iwfs=(int)P(parms->powfs[ipowfs].wfs,jwfs);
			P(locs,count)->locx[jwfs]=parms->wfs[iwfs].thetax*RAD2AS;
			P(locs,count)->locy[jwfs]=parms->wfs[iwfs].thetay*RAD2AS;
		}
		if(!isinf(parms->powfs[ipowfs].hs)){
			style[count]=(0xFF8800<<8)|(4<<4)|2;/*LGS (cross) */
		} else if(!parms->powfs[ipowfs].lo){
			style[count]=(0xFFFF00<<8)|(4<<4)|1;/*HO NGS (circle)*/
		} else if(parms->powfs[ipowfs].order>1){
			style[count]=(0x0000FF<<8)|(4<<4)|4;/*TTF (square)*/
		} else{
			style[count]=(0x0000FF<<8)|(4<<4)|1;/*TT (circle) */
		}
		count++;
		if(!isinf(parms->powfs[ipowfs].hs)){
			legend[count]="LLT";
			const real hs=parms->powfs[ipowfs].hs;
			P(locs,count)=locnew(parms->powfs[ipowfs].nwfs, 0, 0);
			for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
				P(locs,count)->locx[jwfs]=PR(parms->powfs[ipowfs].llt->ox, jwfs)/hs*RAD2AS;
				P(locs,count)->locy[jwfs]=PR(parms->powfs[ipowfs].llt->oy, jwfs)/hs*RAD2AS;
			}
			style[count]=(0xFF8800<<8)|(4<<4)|1;
			count++;
		}
	}/*
	for(int iwfs=0; iwfs<parms->nwfs; iwfs++){
		int ipowfs=parms->wfs[iwfs].powfs;
		int jwfs=P(parms->powfs[ipowfs].wfsind, iwfs);
		if(parms->powfs[ipowfs].llt){
			if(jwfs==0) legend[count]="LLT"; else legend[count]=NULL;
			style[count]=(0xFF8800<<8)|(4<<4)|3|8;//connect LLT to LGS
			P(locs,count)=locnew(2, 0, 0);
			const real hs=parms->powfs[ipowfs].hs;
			P(locs,count)->locx[0]=PR(parms->powfs[ipowfs].llt->ox, jwfs)/hs*RAD2AS;
			P(locs,count)->locy[0]=PR(parms->powfs[ipowfs].llt->oy, jwfs)/hs*RAD2AS;
			P(locs,count)->locx[1]=parms->wfs[iwfs].thetax*RAD2AS;
			P(locs,count)->locy[1]=parms->wfs[iwfs].thetay*RAD2AS;
			count++;
		}
	}*/
	if(count!=ngroup){
		error("count=%d, ngroup=%d. they should equal.\n", count, ngroup);
	}
	real limit[4];
	limit[0]=limit[2]=-totfov/2;
	limit[1]=limit[3]=totfov/2;
	draw(fig, (plot_data){.loc=P(locs), .ngroup=ngroup, .cir=cir},
		(plot_opts_t){.style=style, .legend=legend, .limit=limit, .title="Asterism", .xlabel="x (arcsec)", .ylabel="y (arcsec)", .always=1}, "%s", fn);
	dfree(cir);
	cellfree(locs);
	free(style);
}
/**
   Plot grid points, amplitude maps and NCPA.

   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
   @param[in] aper The aperture struct.
   @param[in] recon The reconstruction struct. May be NULL.
*/
void plot_setup(const parms_t* parms, const powfs_t* powfs,
	const aper_t* aper, const recon_t* recon){
	plot_dir("Aperture", parms, parms->sim.fov*RAD2AS, "fov");/*plot wfs/evaluation direction */
	if(recon){
		if(parms->plot.setup>1){
			plot_loc("Aperture", parms, 1, 0, recon->ploc, 0, "ploc");
			plot_loc("Aperture", parms, 1, 0, recon->floc, 0, "floc");
		}
		for(int idm=0; idm<parms->ndm; idm++){
			real ht=parms->dm[idm].ht;
			plot_loc("Aperture", parms, 2, 1, P(recon->aloc,idm), ht, "aloc %d", idm);
			/*if(recon->actcpl){
				draw_opd("Aperture", P(recon->aloc, idm), P(recon->actcpl, idm),
					(plot_opts_t){.title="DM Actuator Coupling Factor", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "actcpl %d", idm);
			}*/
		}
		if(parms->plot.setup>1){
			for(int ips=0; ips<recon->npsr; ips++){
				const real ht=P(recon->ht,ips);
				plot_loc("Aperture", parms, 1, 0, P(recon->xloc,ips), ht, "xloc %02d", ips);
			}
		}
	}
	draw_opd("Aperture", aper->locs, aper->amp1,
		(plot_opts_t){.title="Performance Evaluation Amplitude Map", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "aper");

	for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
		for(int iamp=0; iamp<PN(powfs[ipowfs].amp); iamp++){
			int iwfs=(int)P(parms->powfs[ipowfs].wfs,iamp);
			if(parms->plot.setup>1){
				draw_opd("Aperture", powfs[ipowfs].loc, P(powfs[ipowfs].amp,iamp),
					(plot_opts_t){.title="WFS Amplitude Map", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "amp wfs%d", iwfs);
			}
			if(powfs[ipowfs].saloc->nloc>4){
				draw_opd("Aperture", powfs[ipowfs].saloc, P(powfs[ipowfs].saa,iamp),
					(plot_opts_t){.title="WFS Subaperture Amplitude", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "saa wfs%d ", iwfs);
			}
		}
		for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
			int iwfs=(int)P(parms->powfs[ipowfs].wfs,jwfs);
			if(powfs[ipowfs].gradoff){
				draw_grad("Goff", powfs[ipowfs].saloc, PR(powfs[ipowfs].saa, jwfs), P(powfs[ipowfs].gradoff, jwfs),
					parms->plot.grad2opd, parms->powfs[ipowfs].trs,
						(plot_opts_t){.title="WFS Offset", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "Gncpa %d", iwfs);
			}
			if(powfs_model(&powfs[ipowfs])&&powfs_model(&powfs[ipowfs])->cogmask){
				draw_ints("Gmask", powfs[ipowfs].saloc, powfs_model(&powfs[ipowfs])->cogmask,
					(plot_opts_t){.title="WFS CoG Mask", .xlabel="x", .ylabel="y", .always=1}, "WFS %2d", iwfs);
			}
		}
		const dcell* sanea=powfs_sanea(&powfs[ipowfs]);
		if(sanea){
			//const real neathres=0.33*(parms->powfs[ipowfs].type==WFS_SH?parms->powfs[ipowfs].pixtheta:parms->powfs[ipowfs].fieldstop);
			for(int jwfs=0; jwfs<PN(sanea); jwfs++){
				int iwfs=(int)P(parms->powfs[ipowfs].wfs,jwfs);
				draw_grad("Gnea", powfs[ipowfs].saloc, PR(powfs[ipowfs].saa, jwfs), P(sanea, jwfs),
					0, 0,
						(plot_opts_t){.zlim=0 /*neathres*neathres*/, .title="WFS Subaperture Noise Equivalent Angle (rad^2)", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "Gnea %d", iwfs);
			}
		}
	}
	/*if(recon->floc){
		draw_opd("Aperture", recon->floc, recon->W1,
			(plot_opts_t){.title="DM Fitting Amplitude Map", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "W1");
	}*/
}

/**
   Plot DM commands ac on aloc for each DM if the page is currently displayed.

   @param[in] parms The parameter struct.
   @param[in] recon The reconstruction struct.
   @param[in] ac The DM commands (or modes) for each DM.
   @param[in] modal If set and recon->amod exists, ac is converted from modal to zonal first.
   @param[in] title Title of the plot.
   @param[in] type Prefix of the page name.
*/
void plot_dm(const parms_t *parms, const recon_t *recon, const dcell *ac, int modal, const char *title, const char *type){
	if(!ac) return;
	for(int idm=0; idm<NX(ac); idm++){
		if(!draw_current_format("DM", "%s %d", type, idm) || !P(ac,idm))continue;
		dmat *dmc=NULL;
		if(recon->amod && modal){
			dmm(&dmc, 0, P(recon->amod, idm, idm), P(ac,idm), "nn", 1);
		}else{
			dmc=dref(P(ac,idm));
		}
		draw_opd("DM", P(recon->aloc, idm), dmc,
			(plot_opts_t){.zlim=parms->plot.opdmax, .title=title, .xlabel="x (m)", .ylabel="y (m)"}, "%s %d", type, idm);
		dfree(dmc);
	}
}
/**
   Plot the low order (NGS mode) commands merr projected onto the DMs, if any
   of the corresponding pages is currently displayed.

   @param[in,out] simu The simulation struct. simu->dmtmp is used as temporary storage.
   @param[in] merr The low order (NGS mode) commands.
   @param[in] title Title of the plot.
   @param[in] type Prefix of the page name.
*/
void plot_dm_lo(sim_t *simu, dcell *merr, const char *title, const char *type){
	if(!simu||!merr) return;
	int added=0;
	for(int idm=0; idm<NX(simu->dmtmp); idm++){
		if(draw_current_format("DM", "%s %d", type, idm)){
			if(!added){
				added=1;//add only once
				dcellzero(simu->dmtmp);
				addlow2dm(&simu->dmtmp, simu->parms, simu->recon, merr, 1);
				break;
			}
		}
	}
	if(added){
		plot_dm(simu->parms, simu->recon, simu->dmtmp, 1, title, type);
	}
}
/**
   Plot DM integrator, actual DM commands, TTM command, and the on-axis DM OPD
   during simulation when plot.run is set.

   @param[in,out] simu The simulation struct.
*/
void plot_dmreal(sim_t *simu){
    const parms_t* parms=simu->parms;
	const recon_t* recon=simu->recon;
    if(parms->plot.run){
		if(parms->sim.closeloop){
			plot_dm(parms, recon, P(simu->dmint->mintc, 0), 1, "Deformable Mirror Integrator (Hi)", "Int");
			if(simu->Mint_lo&&!parms->sim.fuseint){
				plot_dm_lo(simu, P(simu->Mint_lo->mintc,0), "Deformable Mirror Integrator (Lo)", "Int Lo");
			}
		}
		if(simu->dmreal){
			//plot_dm(parms, recon, simu->dmcmd, "Deformable Mirror Command", "Cmd");
			plot_dm(parms, recon, simu->dmreal, 0, "Deformable Mirror Command", "Real");

			if(simu->ttmreal&&draw_current("DM", "Real TTM")){
				int idm=0;
				real ptt[3]={0,0,0};
				ptt[1]=P(simu->ttmreal,0);
				ptt[2]=P(simu->ttmreal,1);
				dmat* tmp=dnew(P(recon->aloc,idm)->nloc, 1);
				loc_add_ptt(tmp, ptt, P(recon->aloc,idm));
				draw_opd("DM", P(recon->aloc,idm), tmp,
					(plot_opts_t){.zlim=parms->plot.opdmax, .title="TTM Command", .xlabel="x (m)", .ylabel="y (m)"}, "Real TTM");
				dfree(tmp);
			}

			if(draw_current("DM", "Real OPD OA")){
				dmat* opd=dnew(simu->aper->locs->nloc, 1);
				for(int idm=0; idm<parms->ndm; idm++){
					int ind=parms->evl.nevl*idm;
					simu->evl_propdata_dm[ind].phiout=P(opd);
					CALL_THREAD(simu->evl_prop_dm[ind], 0);
				}
				dscale(opd, -1);
				if(simu->ttmreal){
					real ptt[]={0,0,0};
					ptt[1]=P(simu->ttmreal,0);
					ptt[2]=P(simu->ttmreal,1);
					loc_add_ptt(opd, ptt, simu->aper->locs);
				}

				draw_opd("DM", simu->aper->locs, opd,
					(plot_opts_t){.zlim=parms->plot.opdmax, .title="Deformable Mirror OPD On Axis", .xlabel="x (m)", .ylabel="y (m)"}, "Real OPD OA");
				dfree(opd);
			}
		}
	}
}
/**
   Plot reconstruction results during simulation when plot.run is set: MOAO DM
   commands, DM fitting output, DM error signals, and reconstructed atmosphere.

   @param[in] simu The simulation struct.
*/
void plot_recon(sim_t *simu){
    const parms_t* parms=simu->parms;
	const recon_t* recon=simu->recon;
	if(simu->reconisim<0) return;
	if(parms->plot.run){
		if(simu->dm_wfs){
			for(int iwfs=0; iwfs<parms->nwfs; iwfs++){
				int ipowfs=parms->wfs[iwfs].powfs;
				int imoao=parms->powfs[ipowfs].moao;
				if(imoao<0) continue;
				draw_opd("DM", P(recon->moao[imoao].aloc, 0), P(simu->dm_wfs, iwfs),
					(plot_opts_t){.zlim=parms->plot.opdmax, .title="MOAO DM Command", .xlabel="x(m)", .ylabel="y(m)"}, "WFS %2d", iwfs);
			}
		}
		if(simu->dm_evl){
			int imoao=parms->evl.moao;
			for(int ievl=0; ievl<parms->evl.nevl&&imoao>=0; ievl++){
				draw_opd("DM", P(recon->moao[imoao].aloc,0), P(simu->dm_evl,ievl),
					(plot_opts_t){.zlim=parms->plot.opdmax, .title="MOAO DM Command", .xlabel="x(m)", .ylabel="y(m)"}, "Evl %d", ievl);
			}
		}
		if(parms->recon.alg==RECON_MVR&&simu->dmrecon){
			plot_dm(parms, recon, simu->dmrecon, 1, "Deformable Mirror Fitting Output", "Fit");
		}
		plot_dm(parms, recon, simu->dmerr, 1, "Deformable Mirror Error Signal (Hi)", "Err Hi");

		if(parms->recon.alg==RECON_MVR&&simu->opdr){
			for(int i=0; i<NX(simu->opdr); i++){
				if(P(simu->opdr,i)){
					draw_opd("Opdr", P(recon->xloc,i), P(simu->opdr,i),
						(plot_opts_t){.zlim=parms->plot.opdmax, .title="Reconstructed Atmosphere", .xlabel="x (m)", .ylabel="y (m)"}, "Layer %02d", i);
				}
			}
		}
		plot_dm_lo(simu, simu->Merr_lo, "Deformable Mirror Error Signal (Lo)", "Err Lo");
	}
}
/**
   Plot gradient offset of wfs iwfs, or all wfs if iwfs<0, when plot.run is set.

   @param[in] simu The simulation struct.
   @param[in] iwfs Index of the WFS. A negative value plots all WFS.
*/
void plot_gradoff(sim_t *simu, int iwfs){
	const parms_t *parms=simu->parms;
	if(parms->plot.run){
		if(iwfs<0){
			for(iwfs=0; iwfs<parms->nwfs; iwfs++){
				plot_gradoff(simu, iwfs);
			}
		}else{
			int ipowfs=parms->wfs[iwfs].powfs;
			int jwfs=(int)P(parms->powfs[ipowfs].wfsind, iwfs);
			draw_grad("Goff", simu->powfs[ipowfs].saloc, PR(simu->powfs[ipowfs].saa, jwfs), P(simu->gradoff, iwfs),
				parms->plot.grad2opd, parms->powfs[ipowfs].trs,
					(plot_opts_t){.zlim=parms->plot.gmax, .title="WFS Offset", .xlabel="x (m)", .ylabel="y (m)", .always=1}, "WFS %2d", iwfs);
		}
	}
}
/**
   Plot the OPD of the mode vector err*alpha+cmd*beta on the science aperture
   in the Pupil tab if the page is displayed.

   @param[in] parms The parameter struct.
   @param[in] aper The aperture struct.
   @param[in] hmode Mapping from the modes to OPD on aper->locs.
   @param[in] err The simulated modes. Can be NULL.
   @param[in] alpha Scaling of err.
   @param[in] cmd The control command of the modes. Can be NULL.
   @param[in] beta Scaling of cmd.
   @param[in] title Title of the plot.
   @param[in] fn Name of the page.
*/
void plot_mode_opd(const parms_t *parms, const aper_t *aper, const dsp *hmode, const dmat *err, real alpha,
	const dmat *cmd, real beta, const char *title, const char *fn){
	if(!hmode||(!err&&!cmd)||!draw_current("Pupil", fn)) return;
	dmat *mode=NULL;
	if(err) dadd(&mode, 0, err, alpha);
	if(cmd) dadd(&mode, 1, cmd, beta);
	dmat *opd=dnew(aper->locs->nloc, 1);
	dspmm(&opd, hmode, mode, "nn", 1);
	draw_opdamp("Pupil", aper->locs, opd, aper->amp1,
		(plot_opts_t){.zlim=parms->plot.opdmax, .title=title, .xlabel="x (m)", .ylabel="y (m)"}, "%s", fn);
	dfree(opd);
	dfree(mode);
}
/**
   Record the values val in the time history hist at the steps after the
   previous update up to isim, so that each value is held until the next update,
   and plot the history versus time like the wavefront error when plot.run is
   set. Used for estimators that update every few steps.

   @param[in,out] hist The time history. One line per value, allocated with sim.end steps on first use.
   @param[in,out] isim0 The step of the previous update, updated to isim.
   @param[in] val The values to record.
   @param[in] isim The current time step.
   @param[in] parms The parameter struct.
   @param[in] legend Legends of the lines. Can be NULL.
   @param[in] title Title of the plot.
   @param[in] ylabel Label of the y axis.
   @param[in] fn Name of the tab.
*/
void plot_history(dcell **hist, int *isim0, const dmat *val, int isim, const parms_t *parms,
	const char *const *legend, const char *title, const char *ylabel, const char *fn){
	if(!parms->plot.run||!val||isim>=parms->sim.end) return;
	if(!*hist){
		*hist=dcellnew_same(PN(val), 1, parms->sim.end, 1);
		*isim0=-1;
	}
	for(long i=0; i<PN(val)&&i<NX(*hist); i++){
		for(int j=*isim0+1; j<=isim; j++){
			P(P(*hist, i), j)=P(val, i);
		}
	}
	*isim0=isim;
	draw("Res", (plot_data){.dc=*hist, .maxlen=isim+1, .dx=parms->sim.dt},
		(plot_opts_t){.xylog="nn", .legend=legend, .title=title, .xlabel="Time (s)", .ylabel=ylabel, .always=1}, "%s", fn);
}
/**
   Plot the time history stored in the rows of each cell of ts (nrow*nsim, as
   saved to file), one line per row of each non-empty cell, when the page is
   displayed. The rows are copied to the lines of pt, which are allocated at the
   first draw, and only the steps not yet copied are copied. The caller checks
   plot.run.

   @param[in,out] pt The lines and legend. Allocated at the first draw.
   @param[in] ts The time history of each WFS. Cells may be empty.
   @param[in] nrow The maximum number of rows to plot of each cell.
   @param[in] nstep The number of time steps to plot.
   @param[in] dt The time step.
   @param[in] rowname Names of the rows, appended to "WFS %d" in the legend. Can be NULL.
   @param[in] title Title of the plot.
   @param[in] ylabel Label of the y axis.
   @param[in] fn Name of the tab.
*/
void plot_ts(plot_ts_t *pt, const dcell *ts, int nrow, int nstep, real dt, const char *const *rowname,
	const char *title, const char *ylabel, const char *fn){
	if(!ts||nstep<1||!draw_current("Res", fn)) return;
	if(!pt->lines){
		long nline=0;
		for(long ic=0; ic<PN(ts); ic++){
			const dmat *p=P(ts, ic);
			if(p&&NY(p)>=nstep) nline+=MIN(nrow, NX(p));
		}
		if(!nline) return;
		pt->lines=dcellnew(nline, 1);
		pt->legend=mycalloc(nline, const char *);
		pt->names=mycalloc(32*nline, char);
		long iline=0;
		for(long ic=0; ic<PN(ts); ic++){
			const dmat *p=P(ts, ic);
			if(!p||NY(p)<nstep) continue;
			for(long ir=0; ir<MIN(nrow, NX(p)); ir++){
				P(pt->lines, iline)=dnew(NY(p), 1);
				snprintf(pt->names+32*iline, 32, "WFS %ld%s%s", ic, rowname?" ":"", rowname?rowname[ir]:"");
				pt->legend[iline]=pt->names+32*iline;
				iline++;
			}
		}
		pt->nstep=0;
	}
	long iline=0;
	for(long ic=0; ic<PN(ts); ic++){
		const dmat *p=P(ts, ic);
		if(!p||NY(p)<nstep) continue;
		for(long ir=0; ir<MIN(nrow, NX(p)); ir++){
			dmat *line=P(pt->lines, iline++);
			for(long it=pt->nstep; it<nstep; it++){
				P(line, it)=P(p, ir, it);
			}
		}
	}
	pt->nstep=nstep;
	draw("Res", (plot_data){.dc=pt->lines, .maxlen=nstep, .dx=dt},
		(plot_opts_t){.xylog="nn", .legend=pt->legend, .title=title, .xlabel="Time (s)", .ylabel=ylabel}, "%s", fn);
}
/**
   Free the data of plot_ts().

   @param[in,out] pt The lines and legend, which are freed and reset.
*/
void plot_ts_free(plot_ts_t *pt){
	dcellfree(pt->lines);
	free(pt->names);
	free(pt->legend);
	memset(pt, 0, sizeof(*pt));
}
/**
   Plot PSFs of each wavelength for evaluation direction ievl.

   @param[in] _psf2s The PSF of each wavelength, as real intensity or complex field.
   @param[in] psfname Name of the PSF, used for the tab name.
   @param[in] type 0: open loop, 1: closed loop, 2: diffraction limited.
   @param[in] ievl Index of the evaluation direction.
   @param[in] wvl The wavelengths (m).
   @param[in] zlog Whether to use log scale.
   @param[in] psfmin Minimum value of the color scale.
*/
void plot_psf(const_anycell _psf2s, const char *psfname, int type, int ievl, dmat* wvl, int zlog, real psfmin){
	dmat* psftemp=NULL;
	dmat* psfreal=NULL;
	const char* title;
	switch(type){
		case 2:
			title="Science Diffraction Limited PSF";
			break;
		case 1:
			title="Science Closed Loop PSF";
			break;
		case 0:
			title="Science Open Loop PSF";
			break;
		default:
			title="PSF";
	}
	for(int iwvl=0; iwvl<NX(_psf2s.c); iwvl++){
		char topname[64];
		char tabname[64];
		if(type!=2){
			mysnprintf(topname, sizeof(topname), "PSF %.2f", P(wvl,iwvl)*1e6);
			mysnprintf(tabname, sizeof(tabname), "%s%2d", psfname, ievl);
		}else{
			mysnprintf(topname, sizeof(topname), "PSF DL");
			mysnprintf(tabname, sizeof(tabname), "%s", psfname);
		}
		if(draw_current(topname, tabname)){
			cell* c=P(_psf2s.c, iwvl);
			if(dmat_cast(c)){
				psfreal=dmat_cast(c);
			}else if(cmat_cast(c)){
				if(psftemp&&NX(psftemp)!=c->nx){
					dfree(psftemp);
				}
				cabs2_to(&psftemp, 0, cmat_cast(c), 1);
				psfreal=psftemp;
			}
			draw(topname, (plot_data){.image=psfreal},
				(plot_opts_t){.zlimpair={psfmin,1}, .zlog=zlog, .title=title, .xlabel="x", .ylabel="y"}, "%s", tabname);
		}
	}
	dfree(psftemp);
}
