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
/*
  2009-11-26: changed to rotate OTF instead of psf to comply with the approach
  in wfsints.  this gives slightly larger intensity because max value of OTF is
  preserved which corresponds to the sum of psf.


*/

#include "common.h"
#include "powfs_utils.h"

/**
   Print the noise equivalent angle (NEA) in mas of selected subapertures.

   @param[in] sanea NEA variance (radian^2) of each WFS, nsa x 2 (xx, yy) or more columns.
   @param[in] sprint Indices of subapertures to print for each WFS. If NULL,
   print the subapertures along the +x axis (all if there are no more than 4).
   @param[in] saloc Subaperture locations.
*/
static void print_nea(const dcell* sanea, const lcell* sprint, const loc_t* saloc){
	if(sprint){/*print nea for select subapertures.*/
		for(int ii0=0; ii0<NX(sanea); ii0++){
			lmat* saindex=PR(sprint, ii0, 0);
			info2("sa index   location       noise equivalent angle\n");
			dmat* psanea=P(sanea, ii0);
			for(int ksa=0; ksa<NX(saindex); ksa++){
				long isa=P(saindex, ksa);
				if(isa>=0){
					info2("%8ld: (%5.1f, %5.1f) m, (%6.2f, %6.2f) mas\n",
						isa, saloc->locx[isa], saloc->locy[isa],
						sqrt(P(psanea, isa, 0))*RAD2MAS,
						sqrt(P(psanea, isa, 1))*RAD2MAS);
				}
			}
		}
	} else{
		real dsa=saloc->dx;
		real llimit=-dsa*0.6;
		real ulimit=dsa*0.4;
		info2("sa index   location       noise equivalent angle\n");
		for(int isa=0; isa<saloc->nloc; isa++){
			real locx=saloc->locx[isa];
			real locy=saloc->locy[isa];
			if((locx>=0&&locy>llimit&&locy<ulimit)||saloc->nloc<=4){
				info2("%8d: (%5.1f, %5.1f) m", isa, locx, locy);
				for(int ii0=0; ii0<NX(sanea); ii0++){
					info2(" (%6.2f, %6.2f)",
						sqrt(P(P(sanea, ii0), isa, 0))*RAD2MAS,
						sqrt(P(P(sanea, ii0), isa, 1))*RAD2MAS);
				}//for ii0
				info2(" mas\n");
			}
		}/*isa  */
	}
}

/**
   Generate matched filter and noise equivalent angle for powfs ipowfs from the
   i0, gx, gy in model, and print NEA if srsa is set.

   @param[in] parms The parameter struct.
   @param[in,out] powfs The powfs struct array. model->mtche, model->i0sum, model->i0sumsum, and sanea are set
   (those of powfs.rt with update).
   @param[in] ipowfs Index of the powfs.
   @param[in] update 0: at setup with the modeled i0. 1: i0 is measured during simulation (in powfs.rt.model), with gx, gy along x/y (powfs.radgx is not used).
*/
static void mtch_wrap(const parms_t* parms, powfs_t* powfs, const int ipowfs, int update){
	info("Generating matched filter for powfs %d\n", ipowfs);
	shwfs_model_t* model=update?powfs_model_rt(&powfs[ipowfs]):powfs[ipowfs].model;
	dcell** psanea=update?&powfs[ipowfs].rt.sanea:&powfs[ipowfs].sanea;
	const shwfs_model_mtch_cfg_t mcfg={
		.det=powfs[ipowfs].det,
		.siglev=parms->powfs[ipowfs].siglev,
		.sigrecon=parms->powfs[ipowfs].sigrecon,
		.radgx=update?0:parms->powfs[ipowfs].radgx,
		.mtchcr=parms->powfs[ipowfs].mtchadp?-1:parms->powfs[ipowfs].mtchcr,
		.mtchfft=parms->powfs[ipowfs].mtchfft,
	};
	shwfs_model_mtch(model, psanea, &mcfg);
	if(powfs[ipowfs].lgs&&powfs[ipowfs].lgs->srsa){
		print_nea(*psanea, powfs[ipowfs].sprint, powfs[ipowfs].saloc);
	}
}

/**
   Setup CoG NEA for reconstruction.

   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
   @param[in] ipowfs Index of the powfs.
   @param[in] model The model with i0 and cogmask.
   @param[out] psanea The NEA. Old content is freed and replaced.
*/
static void
setup_shwfs_cog_nea(const parms_t* parms, const powfs_t* powfs, int ipowfs, const shwfs_model_t* model, dcell** psanea){
	TIC;tic;
	const long nsa=powfs[ipowfs].saloc->nloc;
	const int ntry=500;
	const real cogthres=parms->powfs[ipowfs].cogthres;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	rand_t rstat; seed_rand(&rstat, 1);
	if(parms->powfs[ipowfs].type!=WFS_SH){
		error("Only SHWFS is supported\n");
	}
	if(!model||!model->i0){
		if(!parms->powfs[ipowfs].phyusenea){
			error("powfs[%d].i0 is not available, please enable phyusenea.\n", ipowfs);
		}
	}
	info("Compute NEA in CoG using Monte Carlo simulation with %d trials\n", ntry);
	dcellfree(*psanea);
	*psanea=dcellnew(NY(model->i0), 1);

	for(int jwfs=0; jwfs<NX(*psanea); jwfs++){
		dmat** cogmask=model->cogmask?PCOLR(model->cogmask, jwfs):NULL;
		P(*psanea, jwfs)=shwfs_cog_nea(PCOL(model->i0, jwfs), cogmask, powfs[ipowfs].det, jwfs, nsa,
			cogthres, cogoff, ntry, &rstat);
	}

	toc2("setup_shwfs_cog_nea");
}

/**
   Setup the expected sum of the pixels included in CoG for each subaperture
   from i0 with the residual background, to be used as the denominator of CoG
   with sigmatch=0 so that the threshold or mask does not change the gain.

   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
   @param[in] ipowfs Index of the powfs.
   @param[in,out] model The model with i0 and cogmask. cogsum is set.
*/
static void setup_shwfs_cog_sum(const parms_t* parms, const powfs_t* powfs, int ipowfs, shwfs_model_t* model){
	if(!model||!PN(model->i0)){
		warning("powfs%d: i0 is not available. CoG uses the expected signal level as the denominator, so the threshold reduces its gain.\n", ipowfs);
		return;
	}
	const long nsa=NX(model->i0);
	const long ncol=NY(model->i0);
	dfree(model->cogsum);
	model->cogsum=dnew(nsa, ncol);
	for(long jwfs=0; jwfs<ncol; jwfs++){
		//mean of the image in simulation with background added and calibrated background removed.
		shwfs_cog_sum(PCOL(model->cogsum, jwfs), PCOL(model->i0, jwfs),
			model->cogmask?PCOLR(model->cogmask, jwfs):NULL, powfs[ipowfs].det, jwfs,
			nsa, parms->powfs[ipowfs].cogthres, parms->powfs[ipowfs].cogoff);
	}
}

/**
   Setup cogmask for CoG calculation.

   @param[in] parms The parameter struct.
   @param[in] ipowfs Index of the powfs.
   @param[in,out] model The model with i0. cogmask is set.
*/
static void setup_shwfs_cog_mask(const parms_t* parms, int ipowfs, shwfs_model_t* model){
	if(!model || !PN(model->i0)) {
		error("setting up cogmask requires i0 to be available\n");
		return;
	}
	dbg("powfs%d: generating cog_mask\n", ipowfs);
	dcellfree(model->cogmask);
	model->cogmask=shwfs_cog_mask(model->i0, parms->powfs[ipowfs].cogmask);
	if(parms->save.setup){
		writebin(model->cogmask, "powfs%d_cogmask", ipowfs);
	}
}

/**
   Setup gradient offset for CoG so that the CoG of i0 gives zero gradient.

   @param[in] parms The parameter struct.
   @param[in,out] powfs The powfs struct array. gradoff is updated.
   @param[in] ipowfs Index of the powfs.
*/
static void setup_shwfs_cog_gradoff(const parms_t* parms, powfs_t* powfs, int ipowfs){
	if(!powfs[ipowfs].model || !PN(powfs[ipowfs].model->i0)) {
		error("setting up gradoff requires i0 to be available\n");
		return;
	}
	const long nsa=powfs[ipowfs].saloc->nloc;
	const int nwfs=parms->powfs[ipowfs].nwfs;
	const real cogthres=parms->powfs[ipowfs].cogthres;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	shwfs_model_t* model=powfs[ipowfs].model;
	if(parms->powfs[ipowfs].type!=WFS_SH){
		error("Only SHWFS is supported\n");
	}
	info("Compute gradient offset \n");
	dcellfree(powfs[ipowfs].gradoff);
	if(!powfs[ipowfs].gradoff){
		powfs[ipowfs].gradoff=dcellnew_same(parms->powfs[ipowfs].nwfs, 1, 2*nsa, 1);
	} else{
		warning("powfs%d: will add to existing gradoff.\n", ipowfs);
	}

	for(int jwfs=0; jwfs<nwfs; jwfs++){
		shwfs_cog_gradoff(P(powfs[ipowfs].gradoff, jwfs), PCOLR(model->i0, jwfs),
			model->cogmask?PCOLR(model->cogmask, jwfs):NULL, nsa, cogthres, cogoff, powfs[ipowfs].det);
	}

	if(parms->save.setup){
		writebin(powfs[ipowfs].gradoff, "powfs%d_cog_gradoff", ipowfs);
	}
}

/**
   Setup the CoG references from i0 as configured: the pixel mask, the gradient
   offset, the sum of the included pixels (sigmatch=0), and the NEA for
   reconstruction. The CoG counterpart of mtch_wrap().

   With update set, i0 is the average of the measured images (after sodium
   profile fitting in dither_post()), which already include the residual
   background (zero with the default powfs.bkgrndc=1) and the actual
   wavefront. The gradient offset is then not recomputed, as the CoG of i0
   is the signal to measure and the sodium fitting maintains simu->gradoff.

   @param[in] parms The parameter struct.
   @param[in,out] powfs The powfs struct array.
   @param[in] ipowfs Index of the powfs.
   @param[in] update 0: at setup with the modeled i0. 1: i0 is measured during simulation (in powfs.rt.model; the model and NEA of powfs.rt are set).
*/
static void cog_wrap(const parms_t* parms, powfs_t* powfs, int ipowfs, int update){
	shwfs_model_t* model=update?powfs_model_rt(&powfs[ipowfs]):powfs[ipowfs].model;
	dcell** psanea=update?&powfs[ipowfs].rt.sanea:&powfs[ipowfs].sanea;
	if(parms->powfs[ipowfs].cogmask>0){
		setup_shwfs_cog_mask(parms, ipowfs, model);
	}
	if(parms->powfs[ipowfs].cogcalib&&!update){
		setup_shwfs_cog_gradoff(parms, powfs, ipowfs);
	}
	if(parms->powfs[ipowfs].sigmatch==SIGMATCH_NONE&&(parms->powfs[ipowfs].cogthres||parms->powfs[ipowfs].cogoff||parms->powfs[ipowfs].cogmask>0)){
		setup_shwfs_cog_sum(parms, powfs, ipowfs, model);
	}
	if(update||!parms->powfs[ipowfs].phyusenea){//NEA from the measured i0 during simulation
		setup_shwfs_cog_nea(parms, powfs, ipowfs, model, psanea);
	}
}

/**
   Generate the pixel processing references and the NEA of powfs ipowfs from
   the model images: the matched filter (mtch_wrap()) or the CoG references
   (cog_wrap()), as needed by the gradient types in use.

   @param[in] parms The parameter struct.
   @param[in,out] powfs The powfs struct array.
   @param[in] ipowfs Index of the powfs.
   @param[in] update 0: at setup from the modeled i0, for powfs.phytype_recon and
   phytype_sim (powfs.model and sanea are set). 1: during simulation from the
   measured i0 in powfs.rt.model, for powfs.phytype_sim2 (powfs.rt.model and
   rt.sanea are set).
*/
void shwfs_model_update(const parms_t* parms, powfs_t* powfs, int ipowfs, int update){
	if(update){
		const int ptype2=parms->powfs[ipowfs].phytype_sim2;
		if(ptype2==PTYPE_MF){
			mtch_wrap(parms, powfs, ipowfs, 1);
		}else if(ptype2==PTYPE_COG){
			cog_wrap(parms, powfs, ipowfs, 1);
		}
	}else{
		if(parms->powfs[ipowfs].phytype_recon==PTYPE_MF||parms->powfs[ipowfs].phytype_sim==PTYPE_MF){
			mtch_wrap(parms, powfs, ipowfs, 0);
			if(parms->save.setup){
				writebin(powfs[ipowfs].model->mtche, "powfs%d_mtche", ipowfs);
			}
		}
		if(parms->powfs[ipowfs].phytype_sim==PTYPE_COG&&parms->powfs[ipowfs].skip!=3){
			cog_wrap(parms, powfs, ipowfs, 0);
		}
		if(parms->save.setup){
			writebin(powfs[ipowfs].sanea, "powfs%d_sanea", ipowfs);
		}
	}
}

/**
   Calculate gradients using the specified algorithm with shwfs_grad().

   @param[in,out] pgrad Gradients (rad); allocated if NULL. Values of vignetted subapertures are not updated.
   @param[in] ints Subaperture images of this WFS (nsa*1), or of all the WFS of the powfs (nsa*nwfs).
   @param[in] parms Simulation parameters.
   @param[in] powfs WFS configuration.
   @param[in] iwfs Index of the WFS.
   @param[in] phytype The gradient algorithm (PTYPE_*).
   @param[in] bkgrnd 1: the images contain the residual background of the detector (noisy images from shwfs_det_noise()). 0: noise free or model images.
*/
void shwfs_grad_wrap(dmat** pgrad, const dcell* ints, const parms_t* parms, const powfs_t* powfs, const int iwfs, const int phytype, int bkgrnd){
	const int ipowfs=parms->wfs[iwfs].powfs;
	const int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	const shwfs_grad_cfg_t cfg={
		.type=phytype,
		.icol=wfsind,
		.saa=PR(powfs[ipowfs].saa, wfsind),
		.saat=parms->powfs[ipowfs].saat,
		.det=powfs[ipowfs].det,
		.model=powfs_model(&powfs[ipowfs]),
		.sigmatch=parms->powfs[ipowfs].sigmatch,
		.siglev=parms->wfs[iwfs].siglev*parms->powfs[ipowfs].dtrat,
		.cogthres=parms->powfs[ipowfs].cogthres,
		.cogoff=parms->powfs[ipowfs].cogoff,
		.bkgrnd=bkgrnd,
	};
	shwfs_grad(pgrad, ints, &cfg);
}

/**
   Check whether an existing ETF matches the sodium profile column and range.

   @param[in] etf The ETF. May be NULL.
   @param[in] col Column of the sodium profile. A fractional column never matches.
   @param[in] hs Range to the sodium layer (m).
   @param[in] thresh Tolerance of the range (m). 0 for exact match.
   @return 1 if etf is not NULL and matches, 0 otherwise.
*/
static int etf_match(etf_t* etf, real col, real hs, real thresh){
	return (etf&&etf->icol==col&&fabs(etf->hs-hs)<=thresh);
}

/**
   Compute the elongation transfer function of a sodium profile column and range.

   @param[in] powfs The powfs struct of this powfs.
   @param[in] parms The parameter struct.
   @param[in] ipowfs Index of the powfs.
   @param[in] sodium The sodium profiles.
   @param[in] col Column of the sodium profile. If fractional, the ETF is
   interpolated linearly between the two neighboring columns (the ETF is
   linear in the sodium profile) and never matched (etf_t.icol is set to INT_MIN).
   @param[in] deltah Offset of the sodium layer range (m).
   @return The ETF. Newly allocated.
*/
static etf_t* etf_compute(const powfs_t* powfs, const parms_t* parms, int ipowfs, const dcell* sodium, real col, real deltah){
	return shwfs_lgs_etf(powfs->lgs, powfs->det->dtf, sodium, col, parms->powfs[ipowfs].hs+deltah, parms->sim.htel,
		parms->sim.za, !parms->powfs[ipowfs].llt->na_interp);
}

/**
   Save an elongation transfer function computed at setup (save.setup>2).

   @param[in] etf The ETF of each wavelength.
   @param[in] name The name of the file before the wavelength index.
   @param[in] ipowfs Index of the powfs.
*/
static void etf_save(const etf_t* etf, const char* name, int ipowfs){
	for(int iwvl=0; iwvl<etf->nwvl; iwvl++){
		if(etf[iwvl].etf){
			writebin(etf[iwvl].etf, "powfs%d_%s%d", ipowfs, name, iwvl);
		}
	}
}

/**
   Compute the setup elongation transfer function powfs.lgs->etfprep or etfsim.
   An existing ETF is reused if it matches.

   @param[in,out] powfs The powfs struct array. lgs->etfprep or lgs->etfsim is updated.
   @param[in] parms The parameter struct.
   @param[in] ipowfs Index of the powfs.
   @param[in] mode 0: for the model images (etfprep, from sodiumprep if set). 1: for simulation (etfsim).
   @param[in] col Column of the sodium profile to use (see etf_compute()).
   @param[in] deltah Offset of the sodium layer range (m).
   @param[in] thresh Tolerance of the range (m) to reuse an existing ETF. 0 for exact match.
*/
void setup_shwfs_etf(powfs_t *powfs, const parms_t *parms, int ipowfs, int mode, real col, real deltah, real thresh){
	if(!parms->powfs[ipowfs].llt) return;
	shwfs_lgs_t* lgs=powfs[ipowfs].lgs;
	if(mode==0){/*preparation. */
		shwfs_lgs_etf_release(lgs, &lgs->etfprep);
		if(lgs->sodiumprep){
			dbg("Using sodiumprep for etfprep\n");
			lgs->etfprep=etf_compute(&powfs[ipowfs], parms, ipowfs, lgs->sodiumprep, col, deltah);
			if(parms->save.setup>2) etf_save(lgs->etfprep, "etfprep", ipowfs);
		} else if(etf_match(lgs->etfsim, col, parms->powfs[ipowfs].hs+deltah, thresh)){
			lgs->etfprep=lgs->etfsim;
			dbg("Using etfsim as etfprep\n");
		}else{
			lgs->etfprep=etf_compute(&powfs[ipowfs], parms, ipowfs, lgs->sodium, col, deltah);
			if(parms->save.setup>2) etf_save(lgs->etfprep, "etfprep", ipowfs);
		}
	} else if(mode==1){
		if(etf_match(lgs->etfsim, col, parms->powfs[ipowfs].hs+deltah, thresh)){
			dbg2("No need to update etfsim\n");
		} else{
			shwfs_lgs_etf_release(lgs, &lgs->etfsim);
			lgs->etfsim=etf_compute(&powfs[ipowfs], parms, ipowfs, lgs->sodium, col, deltah);
			if(parms->save.setup>2) etf_save(lgs->etfsim, "etfsim", ipowfs);
		}
	} else{
		error("Invalid mode=%d\n", mode);
	}
}

/**
   Clear a runtime ETF (powfs.rt.etfsim or etfsim2) and free it unless another
   ETF (of powfs.lgs or powfs.rt) shares it.

   @param[in,out] p The powfs struct of this powfs.
   @param[in,out] petf &p->rt.etfsim or &p->rt.etfsim2. Set to NULL.
*/
void powfs_runtime_etf_release(powfs_t* p, etf_t** petf){
	etf_t* etf=*petf;
	*petf=NULL;
	if(etf&&etf!=p->lgs->etfprep&&etf!=p->lgs->etfsim&&etf!=p->rt.etfsim&&etf!=p->rt.etfsim2){
		etf_free_do(etf);
	}
}

/**
   Update the runtime elongation transfer function of the evolving sodium
   profile and range (powfs.rt.etfsim or etfsim2). The setup ETFs are not
   modified. An existing ETF is reused if it matches exactly.

   @param[in,out] powfs The powfs struct array. rt.etfsim or rt.etfsim2 is updated.
   @param[in] parms The parameter struct.
   @param[in] ipowfs Index of the powfs.
   @param[in] second 0: the ETF at the start of the interpolation interval (etfsim). 1: at the end (etfsim2).
   @param[in] col Column of the sodium profile to use (see etf_compute()).
   @param[in] deltah Offset of the sodium layer range (m).
*/
void powfs_runtime_etf(powfs_t* powfs, const parms_t* parms, int ipowfs, int second, real col, real deltah){
	if(!parms->powfs[ipowfs].llt) return;
	powfs_t* p=&powfs[ipowfs];
	const real hs=parms->powfs[ipowfs].hs+deltah;
	if(!second){
		if(etf_match(powfs_etfsim(p), col, hs, 0)){
			dbg2("No need to update etfsim\n");
		} else{
			powfs_runtime_etf_release(p, &p->rt.etfsim);
			if(etf_match(p->rt.etfsim2, col, hs, 0)){
				dbg2("reuse etfsim2 as etfsim.\n");
				p->rt.etfsim=p->rt.etfsim2;
			} else{
				p->rt.etfsim=etf_compute(p, parms, ipowfs, p->lgs->sodium, col, deltah);
			}
		}
	} else{
		if(etf_match(p->rt.etfsim2, col, hs, 0)){
			dbg2("No need to update etfsim2\n");
		} else{
			powfs_runtime_etf_release(p, &p->rt.etfsim2);
			p->rt.etfsim2=etf_compute(p, parms, ipowfs, p->lgs->sodium, col, deltah);
		}
	}
}

/**
   The model of the images in use: the one updated during simulation if any,
   otherwise the setup one.

   @param[in] p The powfs struct of this powfs.
   @return powfs.rt.model or powfs.model. May be NULL.
*/
const shwfs_model_t* powfs_model(const powfs_t* p){
	return p->rt.model?p->rt.model:p->model;
}

/**
   The NEA in use: the one updated during simulation if any, otherwise the setup one.

   @param[in] p The powfs struct of this powfs.
   @return powfs.rt.sanea or powfs.sanea. May be NULL.
*/
const dcell* powfs_sanea(const powfs_t* p){
	return p->rt.sanea?p->rt.sanea:p->sanea;
}

/**
   The simulation ETF in use: the one of the evolving sodium profile if any,
   otherwise the setup one.

   @param[in] p The powfs struct of this powfs.
   @return powfs.rt.etfsim or powfs.lgs->etfsim. NULL without LGS.
*/
etf_t* powfs_etfsim(const powfs_t* p){
	return p->rt.etfsim?p->rt.etfsim:(p->lgs?p->lgs->etfsim:NULL);
}

/**
   The model of the images to modify during simulation: powfs.rt.model, made
   from the fields of powfs.model that dither_post() modifies (i0, gx, gy,
   mtche, i0sum, i0sumsum, cogmask, cogsum) at the first call of a seed.

   @param[in,out] p The powfs struct of this powfs.
   @return powfs.rt.model.
*/
shwfs_model_t* powfs_model_rt(powfs_t* p){
	if(!p->rt.model){
		shwfs_model_t* out=p->rt.model=mycalloc(1, shwfs_model_t);
		const shwfs_model_t* in=p->model;
		if(in){
			out->i0=dcelldup(in->i0);
			out->gx=dcelldup(in->gx);
			out->gy=dcelldup(in->gy);
			out->mtche=dcelldup(in->mtche);
			out->cogmask=dcelldup(in->cogmask);
			out->i0sum=ddup(in->i0sum);
			out->i0sumsum=ddup(in->i0sumsum);
			out->cogsum=ddup(in->cogsum);
			out->bkgrnd=in->bkgrnd;
		}
	}
	p->rt.modified=1;
	return p->rt.model;
}

/**
   The NEA to modify during simulation: powfs.rt.sanea, a copy of powfs.sanea
   at the first call of a seed.

   @param[in,out] p The powfs struct of this powfs.
   @return powfs.rt.sanea.
*/
dcell* powfs_sanea_rt(powfs_t* p){
	if(!p->rt.sanea){
		p->rt.sanea=dcelldup(p->sanea);
	}
	p->rt.modified=1;
	return p->rt.sanea;
}

/**
   Discard the data of powfs ipowfs changed during simulation (powfs.rt), so
   that the setup data are used again, at the start of each seed (and when
   freeing powfs).

   @param[in] parms The parameter struct. NULL to only free the data.
   @param[in,out] powfs The powfs struct array.
   @param[in] ipowfs Index of the powfs.
   @return 1 if the model or NEA was modified, plus 2 if the ETF was, so that the GPU copies need an update.
*/
int powfs_runtime_reset(const parms_t* parms, powfs_t* powfs, int ipowfs){
	powfs_t* p=&powfs[ipowfs];
	int changed=p->rt.modified?1:0;
	if(p->rt.etfsim||p->rt.etfsim2){
		changed|=2;
		powfs_runtime_etf_release(p, &p->rt.etfsim2);
		powfs_runtime_etf_release(p, &p->rt.etfsim);
	}
	shwfs_model_free(p->rt.model);
	dcellfree(p->rt.sanea);
	sodium_fit_cache_free(p->rt.sodium_cache);
	memset(&p->rt, 0, sizeof(p->rt));
	if(parms){
		p->rt.phytype_sim=parms->powfs[ipowfs].phytype_sim;
	}
	return changed;
}

/**
   Read cell array from file specified by whole name or prefix.

   @param[in] file File name or prefix. Files file_powfs%d.bin, file_wfs%d.bin, and file are tried in order.
   @param[in] parms Simulation parameters.
   @param[in] ipowfs Index of the powfs.
   @return Newly allocated cell array; the caller frees it. NULL if file is NULL.
*/
dcell* readwfs(const char* file, const parms_t* parms, int ipowfs){
	dcell* res=0;
	int iwfs0=(int)P(parms->powfs[ipowfs].wfs,0);
	if(!file){
		return res;
	} else if(zfexist("%s_powfs%d.bin", file, ipowfs)){
	//info2("using %s_powfs%d.bin\n", file, ipowfs);
		res=dcellread("%s_powfs%d.bin", file, ipowfs);
	} else if(zfexist("%s_wfs%d.bin", file, iwfs0)){
		res=dcellnew(parms->powfs[ipowfs].nwfs, 1);
		for(int jwfs=0; jwfs<NX(res); jwfs++){
			int iwfs=(int)P(parms->powfs[ipowfs].wfs,jwfs);
			//info2("using %s_wfs%d.bin\n", file, iwfs);
			P(res,jwfs)=dread("%s_wfs%d.bin", file, iwfs);
		}
	} else if(zfexist("%s",file)){
	//info2("using %s\n", file);
		res=dcellread("%s", file);
	} else{
		error("%s_powfs%d.bin or %s_wfs%d.bin not found\n", file, ipowfs, file, iwfs0);
	}
	return res;
}

/**
   Compute spherical aberration in LGS WFS gradients for all sodium profile columns. Results are saved to
   rmod_mf and rmod_cg.

   Notice that powfs[ipowfs].model->mtche, i0 and i0sum are freed and set to NULL, and the elongation
   transfer function is overwritten.

   @param[in] parms Simulation parameters.
   @param[in,out] powfs WFS configuration.
   @param[in] recon Reconstructor.
   @param[in] iwfs Index of the WFS.
*/
void lgs_wfs_sph_psd(const parms_t* parms, powfs_t* powfs, recon_t* recon, const int iwfs){
	int ipowfs=parms->wfs[iwfs].powfs;
	/*First save matched filter and i0*/
	dcell* mtche=powfs[ipowfs].model->mtche;
	dcell* i0=powfs[ipowfs].model->i0;
	dmat* i0sum=powfs[ipowfs].model->i0sum;
	powfs[ipowfs].model->mtche=0;
	powfs[ipowfs].model->i0=0;
	powfs[ipowfs].model->i0sum=0;
	//writebin(i0, "i0_initial");
	//writebin(mtche, "mtche_initial");
	dmat* opd=zernike(recon->ploc, parms->aper.d, 2, 15, 1);
	//writebin(opd, "ropd");
	dmat* GR=0;
	const int iwfsr=parms->recon.glao?ipowfs:iwfs;//GP and saneai are indexed by reconstruction WFS
	dspmm(&GR, P(recon->GP,iwfsr), opd, "nn", 1);
	dfree(opd);
	dmat* RR=dpinv(GR, P(recon->saneai,iwfsr,iwfsr));
	//writebin(GR, "GR");
	//writebin(RR, "RR");
	long nsa=powfs[ipowfs].saloc->nloc;
	dmat* gradmf=dnew(nsa, 2);
	dmat* gradcg=dnew(nsa, 2);
	int ncol=1000;
	int dtrat=parms->powfs[ipowfs].llt->coldtrat;
	dmat* rmodmf=dnew(NX(RR), (ncol+dtrat-1)/dtrat);
	dmat* rmodcg=dnew(NX(RR), (ncol+dtrat-1)/dtrat);
	real scale=1;
	real pixthetax=parms->powfs[ipowfs].radpixtheta;
	real pixthetay=parms->powfs[ipowfs].pixtheta;
	const int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	real* srot=(parms->powfs[ipowfs].radpix)?
		P(PR(powfs[ipowfs].lgs->srot,wfsind,0)):NULL;
	const real cogthres=parms->powfs[ipowfs].cogthres;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	for(int icol=0; icol<ncol; icol+=dtrat){
		setup_shwfs_etf(powfs, parms, ipowfs, 0, icol, 0, 0);
		dcell *i0_new=0;

		gensei(&i0_new, NULL, NULL, NULL,
			powfs[ipowfs].model->sepsf, powfs[ipowfs].det->dtf, powfs[ipowfs].lgs->etfprep,
			powfs[ipowfs].saa, parms->powfs[ipowfs].radgx?powfs[ipowfs].lgs->srot:NULL,
			parms->powfs[ipowfs].siglevs, parms->wfs[iwfs].wvlwts, NULL,
			parms->powfs[ipowfs].i0scale, parms->powfs[ipowfs].mtchstc);

		//writebin(i0_new, "i0_%d", icol);
		for(long isa=0; isa<nsa; isa++){
			real geach[3]={0,0,0};
			dmulvec(geach, P(mtche,isa), P(P(i0_new,isa)), 1);//third row: intensity relative to i0 (see mtch())
			if(parms->powfs[ipowfs].sigmatch==SIGMATCH_SA){
				scale=1./geach[2];
			}else if(parms->powfs[ipowfs].sigmatch){
				scale=P(i0sum,isa)/dsum(P(i0_new,isa));
			}
			P(gradmf,isa)=geach[0]*scale;
			P(gradmf,isa+nsa)=geach[1]*scale;
			{
				dcog(geach, P(i0_new, isa), 0, 0, cogthres, cogoff, 0, NULL);
				geach[0]*=pixthetax;
				geach[1]*=pixthetay;
				if(srot){
					real theta=srot[isa];
					real cx=cos(theta);
					real sx=sin(theta);
					real tmp=geach[0]*cx-geach[1]*sx;
					geach[1]=geach[0]*sx+geach[1]*cx;
					geach[0]=tmp;
				}
				P(gradcg,isa)=geach[0];
				P(gradcg,isa+nsa)=geach[1];
			}

		}
		dcellfree(i0_new);
		dmulvec(PCOL(rmodmf, icol/dtrat), RR, P(gradmf), 1);
		dmulvec(PCOL(rmodcg, icol/dtrat), RR, P(gradcg), 1);
	}
	dfree(GR);
	dfree(RR);
	writebin(rmodmf, "rmod_mf");
	writebin(rmodcg, "rmod_cg");
	dfree(rmodmf);
	dfree(rmodcg);
	dfree(gradmf);
	dfree(gradcg);
	dcellfree(mtche);
	dcellfree(i0);
	dfree(i0sum);
}
/**
   The physical optics interaction matrix of modes of a Shack-Hartmann
   reconstruction WFS, e.g., the segment modes (recon.segment_phy) or the points
   of ploc (powfs.gtype_recon=2): the gradients of the subapertures that each
   mode changes, computed by shwfs_mkg_phy() with the images (shwfs_ints()) at
   the operating point and the gradient algorithm and model of the images in use
   (shwfs_grad(), as shwfs_grad_wrap()). The operating point is the calibrated
   OPD of the WFS (powfs.opdbias, to which the loop converges), the static OPD of
   the uplink, and the ETF of the simulation, without turbulence or noise.

   @param[in] parms The parameter struct.
   @param[in] powfs The powfs struct array.
   @param[in] iwfsr The reconstruction WFS index.
   @param[in] modes OPD of each mode (column) on powfs[].loc.
   @param[in] step Peak OPD of the step of each mode, in units of the shortest wavelength of the WFS.
   @return The interaction matrix (2nsa*nmod), or NULL if the WFS does not use physical optics.
*/
dsp *powfs_mkg_phy(const parms_t *parms, const powfs_t *powfs, int iwfsr, const dsp *modes, real step){
	const int ipowfs=parms->wfsr[iwfsr].powfs;
	const powfs_cfg_t *powfsi=&parms->powfs[ipowfs];
	const powfs_t *pw=&powfs[ipowfs];
	const int phytype=pw->rt.phytype_sim;
	if(!(step>0)||!modes||!powfsi->usephy||!pw->det||!pw->lenslet
		||(phytype!=PTYPE_COG&&!powfs_model(pw))){
		return NULL;
	}
	int jwfs=0;//index of the WFS in the powfs
	while(jwfs<powfsi->nwfsr&&P(powfsi->wfsr, jwfs)!=iwfsr) jwfs++;
	const int iwfs=(int)P(powfsi->wfs, jwfs);
	const llt_cfg_t *lltcfg=powfsi->llt;
	dmat *opd=pw->opdbias&&PR(pw->opdbias, jwfs)?ddup(PR(pw->opdbias, jwfs)):dnew(pw->loc->nloc, 1);
	const dmat *lltopd=(pw->lgs&&pw->lgs->llt->opd)?PR(pw->lgs->llt->opd, jwfs, 0):NULL;
	const shwfs_ints_cfg_t icfg={
		.lenslet=pw->lenslet,
		.amp=PR(pw->amp, jwfs),
		.det=pw->det,
		.etf=lltcfg?powfs_etfsim(pw):NULL,
		.illt=lltcfg?(int)P(lltcfg->i, jwfs):0,
		.uplink=lltopd?pw->lgs->llt:NULL,
		.uplink_opd=lltopd,
		.opd=opd,
		.siglev=parms->wfs[iwfs].sigsim*powfsi->dtrat,
		.wvlwts=parms->wfs[iwfs].wvlwts,
	};
	const shwfs_grad_cfg_t gcfg={
		.type=phytype,
		.icol=jwfs,
		.saa=PR(pw->saa, jwfs),
		.saat=powfsi->saat,
		.det=pw->det,
		.model=powfs_model(pw),
		.sigmatch=powfsi->sigmatch,
		.siglev=parms->wfs[iwfs].siglev*powfsi->dtrat,
		.cogthres=powfsi->cogthres,
		.cogoff=powfsi->cogoff,
	};
	const shwfs_mkg_phy_cfg_t cfg={
		.ints=&icfg,
		.grad=&gcfg,
		.modes=modes,
		.step=step*dmin(powfsi->wvl),
	};
	dsp *GS=shwfs_mkg_phy(&cfg);
	dfree(opd);
	return GS;
}
