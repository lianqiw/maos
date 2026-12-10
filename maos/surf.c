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
#include <ctype.h>
#include "common.h"
#include "surf.h"
#include "recon_utils.h"
#include "powfs.h"
#include "plot_utils.h"
/**
   \file surf.h
   Setup NCPA surfaces for WFS and Performance evaluation.
*/

/**
   Setup tilted surface (M3) by ray tracing from the tilted surface to WFS and
   Science grid.

   \todo Merge setup_tsurf, setup_surf, and setup_powfs_ncpa. Be careful about
   which NCPA is compensated by WFS offsets. setup_tsurf and setup_surf act on
   surfaces intersect with most WFS and science, while setup_powfs_ncpa act on
   individual surfaces for each WFS. Maybe it is good idea to keep them
   separate.


   2011-09-07:
   Relocate simu->surfwfs to powfs.opdadd In order to perserve surface for different seeds

   Treated as common path aberration

   @param[in] parms Simulation parameters.
   @param[in,out] aper Aperture data; opdadd and opdbias are accumulated.
   @param[in,out] powfs WFS configuration; opdbias is accumulated. May be NULL.
   @param[in] recon Reconstructor; floc is used for NCPA calibration.
*/

static void
setup_surf_tilt(const parms_t* parms, aper_t* aper, powfs_t* powfs, recon_t* recon){
	info2("Setting up tilt surface (M3)\n");
	rmapcell* tsurf=rmapcellnew( parms->ncpa.ntsurf, 1);
	for(int itsurf=0; itsurf< parms->ncpa.ntsurf; itsurf++){
		char* fn= parms->ncpa.tsurf[itsurf];
		info2("Loading tilt surface from %s\n", fn);
		P(tsurf, itsurf)=rmapread("%s", fn);
	}
	for(int ievl=0; ievl<parms->evl.nevl; ievl++){
		for(int itsurf=0; itsurf< parms->ncpa.ntsurf; itsurf++){
			m3proj(P(tsurf, itsurf), P(aper->opdadd, ievl), aper->locs,
				P(parms->evl.thetax, ievl), P(parms->evl.thetay, ievl), P(parms->evl.hs, ievl));
		}
	}
	if( parms->ncpa.calib){
		for(int ifit=0; ifit< parms->ncpa.ndir; ifit++){
			for(int itsurf=0; itsurf< parms->ncpa.ntsurf; itsurf++){
				m3proj(P(tsurf, itsurf), P(aper->opdbias, ifit), recon->floc,
					P(parms->ncpa.thetax, ifit), P(parms->ncpa.thetay, ifit), P(parms->ncpa.hs, ifit));
			}
		}
	}

	for(int iwfs=0; iwfs<parms->nwfs&&powfs; iwfs++){
		const int ipowfs=parms->wfs[iwfs].powfs;
		const int wfsind=(int)P(parms->powfs[ipowfs].wfsind, iwfs);
		loc_t* locwfs;
		if(powfs[ipowfs].loc_tel){
			warning("We don't handle this case yet. Think carefully when to apply shift.\n");
			locwfs=P(powfs[ipowfs].loc_tel, wfsind);
		} else{
			locwfs=powfs[ipowfs].loc;
		}
		for(int itsurf=0; itsurf< parms->ncpa.ntsurf; itsurf++){
			m3proj(P(tsurf, itsurf), P(powfs[ipowfs].opdbias, wfsind), locwfs,
				parms->wfs[iwfs].thetax, parms->wfs[iwfs].thetay, parms->wfs[iwfs].hs);
		}
	}
	cellfree(tsurf);
}

/**
   Whether the value of the SURFNAME keyword (as returned by search_keyword(),
   followed by the rest of the keywords) is name.

   @param[in] val The value, or NULL.
   @param[in] name The name.
   @return 1 if it matches, 0 otherwise.
*/
static int surfname_is(const char *val, const char *name){
	const size_t n=strlen(name);
	return val&&!strncmp(val, name, n)&&(!val[n]||isspace((unsigned char)val[n])||val[n]==';'||val[n]==',');
}
typedef struct{
	const parms_t* parms;
	aper_t* aper;
	powfs_t* powfs;
	recon_t* recon;
	map_t* surf;
	int isurf;
	int nevl;
	int nwfs;
	int nncpa;
	int isncpa;
	int* evlcover;
	int* wfscover;
	int* ncpacover;
	int opdxcover;
}SURF_DATA;

/**
   Ray trace a surface to aper->opdadd for science directions covered by it.

   @param[in] info Thread data; info->data is SURF_DATA and evaluation directions start to end are processed.
   @return NULL.
*/
static void* prop_surf_evl(thread_t* info){
	SURF_DATA* data=(SURF_DATA*)info->data;
	const parms_t* parms=data->parms;
	const aper_t* aper=data->aper;
	const map_t* surf=data->surf;
	const int* evlcover=data->evlcover;
	for(int ievl=(int)info->start; ievl<info->end; ievl++){
		if(!evlcover[ievl]){
			continue;
		}
		prop(ADDR((propdata_t){.mapin=surf, .ostat=aper->locs->stat, .phiout=P(P(aper->opdadd, ievl)),
			.alpha=1, .hs=P(parms->evl.hs, ievl), .thetax=P(parms->evl.thetax, ievl), .thetay=P(parms->evl.thetay, ievl)}));
	}
	return NULL;
}

/**
   Ray trace a NCPA surface to aper->opdbias on recon->floc for NCPA calibration directions covered by it.

   @param[in] info Thread data; info->data is SURF_DATA and NCPA directions start to end are processed.
   @return NULL.
*/
static void* prop_surf_ncpa(thread_t* info){
	SURF_DATA* data=(SURF_DATA*)info->data;
	const parms_t* parms=data->parms;
	const aper_t* aper=data->aper;
	const recon_t* recon=data->recon;
	const map_t* surf=data->surf;
	const int* ncpacover=data->ncpacover;
	if(!data->isncpa){
		dbg2("Ignore CPA surface %d for aper->opdbias\n", data->isurf);
		return NULL;
	}
	for(int idir=(int)info->start; idir<info->end; idir++){
		if(!ncpacover[idir]) continue;
		prop(ADDR((propdata_t){.mapin=surf, .locout=recon->floc, .phiout=P(P(aper->opdbias, idir)),
			.alpha=1, .hs=P(parms->ncpa.hs, idir), .thetax=P(parms->ncpa.thetax, idir), .thetay=P(parms->ncpa.thetay, idir)}));
	}
	return NULL;
}

/**
   Ray trace a surface to powfs opdbias (NCPA surface) or opdadd (common path surface) for WFS covered by it.

   @param[in] info Thread data; info->data is SURF_DATA and WFS start to end are processed.
   @return NULL.
*/
static void* prop_surf_wfs(thread_t* info){
	SURF_DATA* data=(SURF_DATA*)info->data;
	const parms_t* parms=data->parms;
	const powfs_t* powfs=data->powfs;
	const map_t* surf=data->surf;
	const int* wfscover=data->wfscover;
	for(int iwfs=(int)info->start; iwfs<info->end; iwfs++){
		if(!wfscover[iwfs]){
			continue;
		}
		const int ipowfs=parms->wfs[iwfs].powfs;
		const int wfsind=(int)P(parms->powfs[ipowfs].wfsind, iwfs);
		loc_t* locwfs;
		if(powfs[ipowfs].loc_tel){
			locwfs=P(powfs[ipowfs].loc_tel, wfsind);
		} else{
			locwfs=powfs[ipowfs].loc;
		}
		dcell *opdout=data->isncpa?powfs[ipowfs].opdbias:powfs[ipowfs].opdadd;
		prop(ADDR((propdata_t){.mapin=surf, .locout=locwfs, .phiout=P(P(opdout, wfsind)),
			.alpha=1, .hs=parms->wfs[iwfs].hs, .thetax=parms->wfs[iwfs].thetax, .thetay=parms->wfs[iwfs].thetay, .wrap=1}));
	}
	return NULL;
}

/**
   Setup surface perpendicular to the beam by ray tracing from the surface to
   WFS and Science grid

   @param[in] parms Simulation parameters.
   @param[in,out] aper Aperture data; opdadd and opdbias are accumulated.
   @param[in,out] powfs WFS configuration; opdadd and opdbias are accumulated. May be NULL.
   @param[in] recon Reconstructor; floc is used for NCPA calibration.
*/
static void
setup_surf_perp(const parms_t* parms, aper_t* aper, powfs_t* powfs, recon_t* recon){
	info2("Setting up surface OPD\n");

	const int nevl=parms->evl.nevl;
	const int nwfs=parms->nwfs;
	const int nncpa= parms->ncpa.ndir;
	int* evlcover=mycalloc(nevl, int);
	int* wfscover=mycalloc(nwfs, int);
	int* ncpacover=mycalloc(nncpa, int);
	int opdxcover=1;
	SURF_DATA sdata={parms, aper, powfs, recon, NULL, 0, nevl, nwfs, nncpa, 0, evlcover, wfscover, ncpacover, 0};
	const int nthread=NTHREAD;
	thread_t* tdata_evl=thread_prep(0, nevl, nthread, prop_surf_evl, &sdata);
	thread_t* tdata_wfs=thread_prep(0, nwfs, nthread, prop_surf_wfs, &sdata);
	thread_t* tdata_ncpa=nncpa?thread_prep(0, nncpa, nthread, prop_surf_ncpa, &sdata):NULL;

	for(int isurf=0; isurf< parms->ncpa.nsurf; isurf++){
		char* fn= parms->ncpa.surf[isurf];
		if(!fn) continue;
		info("\nSurface %d:\n", isurf);
		mapcell* surfs=genscreen_str(fn, isurf+1);
		if(!surfs) continue;
		for(int isurf2=0; isurf2<PN(surfs); isurf2++){
			map_t* surf=P(surfs, isurf2);
			if(parms->plot.setup>1){
				draw("Surf", (plot_data){.image=surf->dmat},
					(plot_opts_t){.title="Surface", .xlabel="x", .ylabel="y"}, "surf %d %d", isurf, isurf2);
			}
			const char* strname=search_keyword(surf->keywords, "SURFNAME");
			const char* strevl=search_keyword(surf->keywords, "SURFEVL");
			const char* strwfs=search_keyword(surf->keywords, "SURFWFS");
			const char* stropdx=search_keyword(surf->keywords, "SURFOPDX");
			//pupil rotation. rotate the surface directly
			if(surfname_is(strname, "M1")||surfname_is(strname, "M2")){
				if(parms->aper.rot){
					dmaprot(surf, parms->aper.rot);
				}
			}
			//pupil misregistration
			if(surfname_is(strname, "M1")){
				surf->ox+=P(parms->aper.misreg,0);
				surf->oy+=P(parms->aper.misreg,1);
			}
			int evlct=0;
			int ncover=0;//NCPA if 1, CPA if 2
			if(!strevl){
				info("Does not contain SURFEVL. Assume it covers all evaluation directions.\n");
				for(int ievl=0; ievl<nevl; ievl++){
					evlcover[ievl]=1;
				}
				evlct=nevl;
			} else{
				readstr_numarr((void**)&evlcover, NULL, NULL, nevl, 2, M_INT, "SURFEVL",strevl);
				for(int ievl=0; ievl<nevl; ievl++){
					evlct+=evlcover[ievl]==1?1:0;
				}
				if(evlct>0){
					info2("Covers evl");
					for(int ievl=0; ievl<nevl; ievl++){
						if(evlcover[ievl]){
							info2(" %d", ievl);
						}
					}
					info2("\n");
				}
			}
			if(evlct!=nevl){//only covers some evaluation directions, assume not covering NCPA calibration direction
				for(int idir=0; idir<nncpa; idir++){
					ncpacover[idir]=0;
				}
			} else if(evlct==nevl){
				for(int idir=0; idir<nncpa; idir++){
					ncpacover[idir]=1;
				}
				ncover++;
			}
			if(!parms->sim.idealtomo){//in idealtomo, everything is treated as NCPA
				if(!strwfs){
					info("Does not contain SURFWFS, Assume it covers all WFS.\n");
					for(int iwfs=0;iwfs<nwfs; iwfs++){
						wfscover[iwfs]=1;
					}
					ncover++;
				} else{
					int* input=NULL;
					int ninput=readstr_numarr((void**)&input, NULL, NULL, 0, 0, M_INT, "SURFWFS",strwfs);
					if(ninput==1){
						for(int iwfs=0;iwfs<nwfs; iwfs++){
							wfscover[iwfs]=input[0];
						}
					}else if(ninput==nwfs){
						for(int iwfs=0;iwfs<nwfs; iwfs++){
							wfscover[iwfs]=input[iwfs];
						}
					}else if(ninput==parms->npowfs){
						for(int iwfs=0; iwfs<nwfs; iwfs++){
							const int ipowfs=parms->wfs[iwfs].powfs;
							wfscover[iwfs]=input[ipowfs];
						}
					}else{
						warning("SURFWFS=%s: invalid number of inputs %d\n", strwfs, ninput);
					}
					int nwfscover=0;
					for(int i=0; i<nwfs; i++){
						nwfscover+=wfscover[i]?1:0;
					}
					if(nwfscover){
						info2("Covers WFS");
						for(int i=0; i<nwfs; i++){
							if(wfscover[i]){
								info2(" %d", i);
							}
						}
						info2("\n");
					}
					if(nwfscover==nwfs){
						ncover++;
					}
					free(input);
				}
			}
			if(ncover==2){
				sdata.isncpa=0;
				dbg("Surface %d is CPA\n", isurf);
			}else{
				sdata.isncpa=1;
			}
			if(stropdx){
				real val=readstr_num("SURFOPDX", stropdx, NULL);
				if(isnan(val)){
					warning("SURFOPDX=%s: failed to read int\n", stropdx);
				} else{
					opdxcover=(int)val;
				}
			}
			sdata.surf=surf;
			sdata.opdxcover=opdxcover;
			sdata.isurf=isurf;
			CALL_THREAD(tdata_evl, 0);
			if(powfs){
				CALL_THREAD(tdata_wfs, 0);
			}
			if( parms->ncpa.calib){
				CALL_THREAD(tdata_ncpa, 0);
			}
			//writebin(P(powfs[0].opdadd,0), "wfs0_%d_%s", isurf,  fn);
		}
		cellfree(surfs);
	}
	free(evlcover);
	free(wfscover);
	free(ncpacover);
	free(tdata_evl);
	free(tdata_wfs);
	free(tdata_ncpa);
}

/**
   Right hand side operator for NCPA fitting: xout=xout+HA'*W*aper->opdbias, with HA=recon->HA_ncpa
   tracing rays from DM to the NCPA calibration directions.

   @param[in,out] xout Output DM vector; allocated if NULL and accumulated into.
   @param[in] recon Reconstructor.
   @param[in] aper Aperture data containing opdbias.
*/
static void FitR_NCPA(dcell** xout, recon_t* recon, aper_t* aper){
	const parms_t* parms=global->parms;
	dcell* xp=NULL;
	if(!aper->opdbias){
		warning("No aper->opdbias for NCPA calibration\n");
		return;
	}
	xp=dcelldup(aper->opdbias);
	mkw_apply(xp, recon->W0, recon->W1, parms->ncpa.wt);
	dcellmm(xout, recon->HA_ncpa, xp, "tn", 1);
	dcellfree(xp);
}
/**
   Left hand side operator for NCPA fitting: xout=xout+alpha*HA'*W*HA*xin,
   with HA=recon->HA_ncpa and W the aperture weighting.

   @param[in,out] xout Output DM vector; allocated if NULL and accumulated into.
   @param[in] A Reconstructor (recon_t).
   @param[in] xin Input DM vector.
   @param[in] alpha Scaling factor.
*/
void FitL_NCPA(dcell** xout, const void* A,
	const dcell* xin, const real alpha){
	const recon_t* recon=(const recon_t*)A;
	const parms_t* parms=global->parms;
	dcell* xp=NULL;
	dcellmm(&xp, recon->HA_ncpa, xin, "nn", 1.);
	mkw_apply(xp, recon->W0, recon->W1, parms->ncpa.wt);
	dcellmm(xout, recon->HA_ncpa, xp, "tn", alpha);
	dcellfree(xp);xp=NULL;
	/*dcellmm(&xp,recon->fitNW, xin, "tn", 1);
	dcellmm(xout,recon->fitNW, xp, "nn", alpha);
	dcellfree(xp);
	if(recon->actslave){
	dcellmm(xout, recon->actslave, xin, "nn", 1);
	}*/
}
/**
   Setup ray tracing operator recon->HA_ncpa from DM to the NCPA calibration directions on floc.

   @param[in,out] recon Reconstructor; HA_ncpa is set.
   @param[in] parms Simulation parameters.
*/
static void setup_recon_HAncpa(recon_t* recon, const parms_t* parms){
	const int nevl= parms->ncpa.ndir;
	const int ndm=parms->ndm;
	dspcell* HA=recon->HA_ncpa=dspcellnew(nevl, ndm);
	TIC;tic;
	for(int ievl=0; ievl<nevl; ievl++){
		for(int idm=0; idm<ndm; idm++){
			if( parms->ncpa.calib==2&&idm>0){
				continue;
			}
			P(HA, ievl, idm)=mkh(ADDR((propdata_t){.locin=P(recon->aloc, idm), .locout=recon->floc,
				.hs=P(parms->ncpa.hs, ievl), 
				.thetax=P(parms->ncpa.thetax, ievl),
				.thetay=P(parms->ncpa.thetay, ievl)
				}));
		}
	}
	//We don't handle float ot stuck actuators in NCPA calibration.
	/*if(recon->actfloat){//avoid commanding float actuators
		act_float(recon->aloc, &recon->HA_ncpa, NULL, recon->actfloat);
	}*/
	toc2("HA_ncpa");
	if(parms->save.setup){
		writebin(recon->HA_ncpa, "HA_ncpa");
	}
}
/**
   Add lenslet spherical aberration (powfs.saspherical, RMS in nm) with focus and piston removed to
   powfs[ipowfs].opdbias for every subaperture.

   @param[in] parms Simulation parameters.
   @param[in,out] powfs WFS configuration; opdbias is accumulated.
   @param[in] ipowfs Index of the powfs.
*/
static void lenslet_saspherical(const parms_t* parms, powfs_t* powfs, int ipowfs){
	if(parms->powfs[ipowfs].saspherical!=0){
		if(fabs(parms->powfs[ipowfs].saspherical)<1){
			error("powfs%d: saspherical=%g should be in nm.\n",
				ipowfs, parms->powfs[ipowfs].saspherical);
		}
		real err=parms->powfs[ipowfs].saspherical*1e-9;

		/*
			The OPD is
			Phi=f(r)-a*r^2-b;
			which r^2=x^2+y^2.
			f(r) is r^4 for spherical aberration, or custom formula based on measurement (2013-05-16)

			To simulate focusing the lenslet, we optimize a and b to minimum
			\Int phi^2. For circular lenslet, the end result will be the same as Z11.

			let
			R2=\Int r^2
			R4=\Int r^4
			Rf=\Int f(r)
			Rf2=\Int f(r)*r^2.

			We have
			#b=(R4Rf-R2R6)/(R4-R2R2);
			b=(R2*Rf2-R4*Rf)/(R2*R2-R4*N)
			a=(R4-b*N)/R2;

		*/
		const long nxsa=powfs[ipowfs].lenslet->pts->nxsa;
		//Can be upgraded to actual amplitude for fill factor, but need to use a full subaperture.
		dmat* ampw=dnew(nxsa, nxsa);
		for(int ix=0; ix<nxsa*nxsa; ix++){
			P(ampw, ix)=1;
		}
		dnormalize_sumabs(ampw, 1);

		real nx2=(nxsa-1)*0.5;
		real fill1d=sqrt(parms->powfs[ipowfs].safill2d);
		//normalize x,y from -1 to 1 in clear aperture
		real Rx2=pow(fill1d*nxsa/2, -2);
		dmat* opdi=dnew(nxsa, nxsa);
		real R2=0, R4=0, RfR2=0, Rf=0, RN=0;
		for(int iy=0; iy<nxsa; iy++){
			for(int ix=0; ix<nxsa; ix++){
#define MEASURED_LENSLET 0
				real rr=((iy-nx2)*(iy-nx2)+(ix-nx2)*(ix-nx2))*Rx2;
#if MEASURED_LENSLET
				real xx=(iy-nx2)*(iy-nx2)*Rx2;
				real yy=(ix-nx2)*(ix-nx2)*Rx2;
				P(opdi, ix, iy)=-50.8+49.2*yy+316.6*xx+77.0*yy*yy-309*yy*xx-260.4*xx*xx;
#else
				P(opdi, ix, iy)=rr*rr;
#endif
				real amp=P(ampw, ix, iy);
				R2+=rr*amp;
				R4+=rr*rr*amp;
				Rf+=P(opdi, ix, iy)*amp;
				RfR2+=P(opdi, ix, iy)*rr*amp;
				RN+=amp;
			}
		}
		//real b=(R2*Rf2-R4*R4)/(R2*R2-R4);
		//real a=(R4-b)/R2;
		real b=(R2*RfR2-R4*Rf)/(R2*R2-R4*RN);//fixed in 8/27/2019
		real a=(Rf-b*RN)/R2;
		real var=0;
		for(int iy=0; iy<nxsa; iy++){
			for(int ix=0; ix<nxsa; ix++){
				real rr=((iy-nx2)*(iy-nx2)+(ix-nx2)*(ix-nx2))*Rx2;
				P(opdi, ix, iy)-=a*rr+b;
				var+=P(opdi, ix, iy)*P(opdi, ix, iy)*P(ampw, ix, iy);
			}
		}
		dfree(ampw);
		dscale(opdi, err/sqrt(var));
		for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
			for(int isa=0; isa<powfs[ipowfs].saloc->nloc; isa++){
				for(int i=0; i<nxsa*nxsa; i++){
					P(P(powfs[ipowfs].opdbias, jwfs), nxsa*nxsa*isa+i)+=P(opdi, i);
				}
			}
		}
		dfree(opdi);
	}
}
/**
   Add lenslet defocus specified as P/V (powfs.safocuspv in nm) to powfs[ipowfs].opdbias for every
   subaperture.

   @param[in] parms Simulation parameters.
   @param[in,out] powfs WFS configuration; opdbias is accumulated.
   @param[in] ipowfs Index of the powfs.
*/
static void lenslet_safocuspv(const parms_t* parms, powfs_t* powfs, int ipowfs){
	if(parms->powfs[ipowfs].safocuspv!=0){
		if(fabs(parms->powfs[ipowfs].safocuspv)<1){
			error("powfs%d: safocuspv should be in nm.\n", ipowfs);
		}
		real pv=parms->powfs[ipowfs].safocuspv*1e-9;
		info2("powfs %d: Put in focus p/v value of %g to subaperture\n", ipowfs, pv*1e9);
		const long nxsa=powfs[ipowfs].lenslet->pts->nxsa;
		const long npsa=nxsa*nxsa;
		for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
			real nx2=(nxsa-1)*0.5;
			real Rx2=pow(nx2, -2);//do not use fill2d here as defocus is caused by misregistration.
			real rmax2=2*nx2*nx2*Rx2;
			real scale=pv/rmax2;
			for(int isa=0; isa<powfs[ipowfs].saloc->nloc; isa++){
				for(int iy=0; iy<nxsa; iy++){
					for(int ix=0; ix<nxsa; ix++){
						real rr=((iy-nx2)*(iy-nx2)+(ix-nx2)*(ix-nx2))*Rx2;
						P(P(powfs[ipowfs].opdbias, jwfs), isa*npsa+ix+iy*nxsa)+=rr*scale;
					}
				}
			}
		}
	}
}
/**
   Add Zernike mode NCPA specified by powfs.ncpa (pairs of RMS and Zernike mode index; a negative RMS
   is used as is, otherwise it is randomly scaled for each WFS) to powfs[ipowfs].opdbias.

   @param[in] parms Simulation parameters.
   @param[in,out] powfs WFS configuration; opdbias is accumulated.
   @param[in] ipowfs Index of the powfs.
*/
static void powfs_ncpa(const parms_t *parms, powfs_t *powfs, int ipowfs){
	if(parms->powfs[ipowfs].ncpa){
		dmat *ncpa=parms->powfs[ipowfs].ncpa;
		dbg("ncpa shape is %ldx%ld\n", NX(ncpa), NY(ncpa));
		if(NX(ncpa)%2==0&&NX(ncpa)>2&&NY(ncpa)==1){//reform nx1 factor to 2x(n/2)
			reshape(ncpa, 2, NX(ncpa)/2);
		}
		if(NX(ncpa)!=2){
			error("NCPA is in wrong format: %ldx%ld\n", NX(ncpa), NY(ncpa));
		}
		rand_t rstat;
		seed_rand(&rstat, 1);
		for(long im=0; im<NY(ncpa); im++){
			const real rms=P(ncpa, 0, im);
			const int mod=(int)P(ncpa, 1, im);
			if(mod>0){
				dmat *zer=zernike(powfs[ipowfs].loc, parms->aper.d, 0, 0, -mod);
				for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
					real rms2=rms<0?-rms:rms*(2*randu(&rstat)-1);
					dadd(&P(powfs[ipowfs].opdbias, jwfs, 0), 1, zer, rms2);
				}
				dfree(zer);
			} else{
				error("power law to be implemented\n");
			}
		}
	}
}
/**
   Setup common and non common OPDs from surf and tsurf

   @param[in] parms Simulation parameters.
   @param[in,out] aper Aperture data; opdadd and opdbias are set.
   @param[in,out] powfs WFS configuration; opdadd and opdbias are set.
   @param[in,out] recon Reconstructor; used for NCPA calibration and dm_ncpa is set.
*/
void setup_surf(const parms_t* parms, aper_t* aper, powfs_t* powfs, recon_t* recon){
	if(parms->load.ncpa){
		if( parms->ncpa.nsurf|| parms->ncpa.ntsurf){
			error("Please disable surf and tsurf when load.ncpa is set\n");
		}
		if(zfexist("%s/evl_opdadd.bin", parms->load.ncpa)){
			aper->opdadd=dcellread("%s/evl_opdadd.bin", parms->load.ncpa);
			if(NX(aper->opdadd)!=parms->evl.nevl||P(aper->opdadd, 0)->nx!=aper->locs->nloc){
				error("evl_opdadd is in wrong format\n");
			}
		} else{
			warning("%s/evl_opdadd.bin does not exist.\n", parms->load.ncpa);
		}
		if(zfexist("%s/evl_opdbias.bin", parms->load.ncpa)){
			aper->opdbias=dcellread("%s/evl_opdbias.bin", parms->load.ncpa);
			if(NX(aper->opdbias)!= parms->ncpa.ndir||P(aper->opdbias, 0)->nx!=recon->floc->nloc){
				error("opdbias is in wrong foramt\n");
			}
		} else{
			warning("%s/evl_opdbias.bin does not exist.\n", parms->load.ncpa);
		}
		for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
			if(zfexist("%s/powfs%d_opdadd.bin", parms->load.ncpa, ipowfs)){
				powfs[ipowfs].opdadd=dcellread("%s/powfs%d_opdadd.bin", parms->load.ncpa, ipowfs);
				powfs[ipowfs].opdbias=dcellread("%s/powfs%d_opdbias.bin", parms->load.ncpa, ipowfs);
				if(NX(powfs[ipowfs].opdadd)!=parms->powfs[ipowfs].nwfs){
					error("powfs%d_opdadd is in wrong format, expect %d, got %ld\n", ipowfs,
						parms->powfs[ipowfs].nwfs, NX(powfs[ipowfs].opdadd));
				} else{
					for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
						if(P(powfs[ipowfs].opdadd, jwfs)->nx!=powfs[ipowfs].loc->nloc){
							error("powfs%d_opdadd cell %d is in wrong format\n", ipowfs, jwfs);
						}
					}
				}
			} else{
				warning("%s/powfs%d_opdadd.bin does not exist.\n", parms->load.ncpa, ipowfs);
			}
		}
	} else{
		for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
			if(parms->ncpa.nsurf||parms->ncpa.ntsurf
				||parms->powfs[ipowfs].safocuspv!=0||parms->powfs[ipowfs].saspherical!=0
				||parms->powfs[ipowfs].ncpa){
				if(!powfs[ipowfs].opdadd){
					powfs[ipowfs].opdadd=dcellnew_same(parms->powfs[ipowfs].nwfs, 1, powfs[ipowfs].loc->nloc, 1);
				}
				if(!powfs[ipowfs].opdbias){
					powfs[ipowfs].opdbias=dcellnew_same(parms->powfs[ipowfs].nwfs, 1, powfs[ipowfs].loc->nloc, 1);
				}
			}
			powfs_ncpa(parms, powfs, ipowfs);
			//Setup lenslet aberration
			lenslet_safocuspv(parms, powfs, ipowfs);
			lenslet_saspherical(parms, powfs, ipowfs);
		}

		if(parms->ncpa.nsurf||parms->ncpa.ntsurf){
			if(!aper->opdadd){
				aper->opdadd=dcellnew_same(parms->evl.nevl, 1, aper->locs->nloc, 1);
			}
			if(!aper->opdbias&& parms->ncpa.calib){
				aper->opdbias=dcellnew_same(parms->ncpa.ndir, 1, recon->floc->nloc, 1);
			}
			//opdadd: common surfaces
			//opdbias: non common surfaces
			TIC;tic;
			if( parms->ncpa.ntsurf>0){
				setup_surf_tilt(parms, aper, powfs, recon);
			}
			if( parms->ncpa.nsurf>0){
				setup_surf_perp(parms, aper, powfs, recon);
			}
			toc2("surf prop");
		}
		for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
			if(powfs[ipowfs].opdbias){//add NCPA surfaces to opdadd for ray tracing. Those from dm_ncpa is not added.
				dcelladd(&powfs[ipowfs].opdadd, 1, powfs[ipowfs].opdbias, 1);
				if(!parms->ncpa.calib){//If not calibrating NCPA, we can free opdbias here.
					dcellfree(powfs[ipowfs].opdbias);
				}
			}
		}
		/**
		   note about idealtomo: No need to pass surfaces to DM fitting
		   routine. These are already contained in dm_ncpa which got to add to the
		   DM command. Nothing needs to be done.
		*/
	}

	if( parms->ncpa.calib){//calibrate NCPA
		int any_ncpa=0;
		if(aper->opdbias){
			for(int i=0; i<parms->ncpa.ndir; i++){
				if(dabsmax(P(aper->opdbias, i))>1e-15){
					any_ncpa=1;
					break;
				}
			}
		}

		if(any_ncpa){
			info2("calibrating NCPA\n");
			setup_recon_HAncpa(recon, parms);
			dcell* rhs=NULL;
			FitR_NCPA(&rhs, recon, aper);
			int maxit=40;
			pcg(&recon->dm_ncpa, FitL_NCPA, recon, NULL, NULL, rhs, 1, maxit);
			//don't extrapolate dm_ncpa here.
			dcellfree(rhs);
			if(parms->save.setup){
				writebin(recon->dm_ncpa, "dm_ncpa");
			}
			if(parms->plot.run){
				plot_dm(parms, recon, recon->dm_ncpa, 0, "DM NCPA Offset", "NCPA");
			}
			dspcellfree(recon->HA_ncpa);
		}
		for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
			if(any_ncpa && (!parms->ncpa.offsetdm || parms->powfs[ipowfs].skip==2)){//convert NCPA DM command to gradients.
				dbg("powfs%d: convert dm_ncpa to opdbias\n", ipowfs);
				for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
					int iwfs=(int)P(parms->powfs[ipowfs].wfs, jwfs);
					const real hs=parms->wfs[iwfs].hs;
					const real thetax=parms->wfs[iwfs].thetax;
					const real thetay=parms->wfs[iwfs].thetay;
					for(int idm=0; idm<parms->ndm; idm++){
						if(!P(recon->dm_ncpa, idm)||P(recon->dm_ncpa, idm)->nx==0) continue;
						prop(ADDR((propdata_t){.locin=P(recon->aloc, idm), .phiin=P(P(recon->dm_ncpa, idm)),
							.locout=powfs[ipowfs].loc, .phiout=P(P(powfs[ipowfs].opdbias, jwfs)),
							.alpha=-1, .hs=hs, .thetax=thetax, .thetay=thetay}));
					}
				}
			}
			if(parms->ncpa.ttr&&powfs[ipowfs].opdbias){
			/*remove average tilt from opdbias and same amount from
			  opdadd. Does not need to be very accurate.*/
				for(int jwfs=0; jwfs<parms->powfs[ipowfs].nwfs; jwfs++){
					if(P(powfs[ipowfs].opdbias, jwfs)){
						real ptt[3]={0,0,0};
						loc_calc_ptt(NULL, ptt, powfs[ipowfs].loc, 0, NULL,
							P(PR(powfs[ipowfs].amp, jwfs, 0)), P(P(powfs[ipowfs].opdbias, jwfs)));
						loc_sub_ptt(P(powfs[ipowfs].opdbias, jwfs), ptt, powfs[ipowfs].loc);
						loc_sub_ptt(P(powfs[ipowfs].opdadd, jwfs), ptt, powfs[ipowfs].loc);
					}
				}
			}
		}//for ipowfs
	}

	if(parms->save.setup>1||parms->save.ncpa){
		writebin(aper->opdadd, "evl_opdadd.bin");
		writebin(aper->opdbias, "evl_opdbias.bin");
		for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
			writebin(powfs[ipowfs].opdadd, "powfs%d_opdadd.bin", ipowfs);
			writebin(powfs[ipowfs].opdbias, "powfs%d_opdbias.bin", ipowfs);
		}
	}
	if(parms->ncpa.calib&&parms->ncpa.rmsci&&recon->dm_ncpa&&aper->opdadd){
		//Don't include uncorrectable WFE in science evaluation
		dcellzero(aper->opdadd);
		for(int ievl=0; ievl<parms->evl.nevl; ievl++){
			for(int idm=0; idm<parms->ndm; idm++){
				if(!P(recon->dm_ncpa, idm)||P(recon->dm_ncpa, idm)->nx==0) continue;
				prop(ADDR((propdata_t){.locin=P(recon->aloc, idm), .phiin=P(P(recon->dm_ncpa, idm)),
					.locout=aper->locs, .phiout=P(P(aper->opdadd, ievl)),
					.alpha=1, .hs=P(parms->evl.hs, ievl), 
					.thetax=P(parms->evl.thetax, ievl), .thetay=P(parms->evl.thetay, ievl)}));
			}
		}
		if(parms->save.setup>1){
			writebin(aper->opdadd, "evl_opdadd_correctable.bin");
		}
	}
	dcellfree(aper->opdbias);//only used for NCPA calibration to determine DM bias
}
