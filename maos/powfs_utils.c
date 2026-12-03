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
   Print noise equivalent angle sanea in mas.

   @param[in] sanea NEA variance (radian^2) of each WFS. Each is nsa x 2 (or more) columns.
   @param[in] sprint Indices of subapertures to print for each WFS. If NULL, print subapertures along the +x axis.
   @param[in] saloc Subaperture locations.
*/
void print_nea(const dcell* sanea, const lcell* sprint, const loc_t* saloc){
	//info2("Matched filter sanea:\n");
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
   i0, gx, gy in intstat, and print NEA if srsa is set.

   @param[in] parms The parameter struct.
   @param[in,out] powfs The powfs struct array. intstat->mtche, intstat->i0sum, intstat->i0sumsum, and sanea are set.
   @param[in] ipowfs Index of the powfs.
*/
void mtch_wrap(const parms_t* parms, powfs_t* powfs, const int ipowfs){
	info("Generating matched filter for powfs %d\n", ipowfs);
	const real bkgrnd=parms->powfs[ipowfs].bkgrnd*parms->powfs[ipowfs].dtrat;
	const real bkgrndc=bkgrnd*parms->powfs[ipowfs].bkgrndc;

	intstat_t* intstat=powfs[ipowfs].intstat;
	const dcell* gxs=parms->powfs[ipowfs].mtchfft?0:intstat->gx;
	const dcell* gys=parms->powfs[ipowfs].mtchfft?0:intstat->gy;
	real sigrecon=parms->powfs[ipowfs].sigrecon;
	if(sigrecon<=0){
		if(parms->powfs[ipowfs].siglev>1200){
			sigrecon=1200;
			info("powfs%d: sigrecon is limited to %g for too high siglev %g\n", ipowfs, sigrecon, parms->powfs[ipowfs].siglev);
		}else{
			sigrecon=parms->powfs[ipowfs].siglev;
		}
	}
	real sigratio=sigrecon/parms->powfs[ipowfs].siglev;
	const int mtchadp=parms->powfs[ipowfs].mtchadp;
	int mtchcr=mtchadp?-1:parms->powfs[ipowfs].mtchcr;
	mtch_cell(&intstat->mtche, &powfs[ipowfs].sanea, &intstat->i0sum, &intstat->i0sumsum,
		intstat->i0, gxs, gys, parms->powfs[ipowfs].qe,
		powfs[ipowfs].bkgrnd, powfs[ipowfs].bkgrndc, bkgrnd, bkgrndc,
		parms->powfs[ipowfs].rne, parms->powfs[ipowfs].radpixtheta, parms->powfs[ipowfs].pixtheta,
		parms->powfs[ipowfs].radpix?powfs[ipowfs].srot:NULL, parms->powfs[ipowfs].radgx, mtchcr, sigratio
	);
	if(powfs[ipowfs].srsa){
		print_nea(powfs[ipowfs].sanea, powfs[ipowfs].sprint, powfs[ipowfs].saloc);
	}
}
/**
   Creates WFS pupil mask that is composed of the meta pupil of high order WFS at height hmax*0.7.
   Not finished: not yet used.

   @param[in] parms The parameter struct.
   @param[in] loc The WFS grid.
   @param[in,out] amp Amplitude map on loc. Points outside of the mask are set to 0.
   @param[in] iwfs Index of the WFS.
*/
void wfspupmask(const parms_t* parms, loc_t* loc, dmat* amp, int iwfs){
	long nloc=loc->nloc;
	dmat* ampmask=dnew(nloc, 1);
	real hsi=parms->wfs[iwfs].hs;
	for(int jwfs=0; jwfs<parms->nwfs; jwfs++){
		int jpowfs=parms->wfs[jwfs].powfs;
		if(parms->powfs[jpowfs].lo) continue;
		real hsj=parms->wfs[jwfs].hs;
		real ht=parms->atm.hmax*0.7-parms->wfs[jwfs].hc;
		real r=parms->aper.d*0.5*(1.-ht/hsj)/(1.-ht/hsi);
		real sx=(parms->wfs[jwfs].thetax-parms->wfs[iwfs].thetax)*ht/(1-ht/hsi);
		real sy=(parms->wfs[jwfs].thetay-parms->wfs[iwfs].thetay)*ht/(1-ht/hsi);
		loc_circle_add(ampmask, loc, sx, sy, r, 0, 1);
	}
	for(int i=0; i<nloc; i++){
		if(P(ampmask, i)<0.5) P(amp, i)=0;
	}
	dfree(ampmask);
}
/**
   Check whether an existing ETF matches the sodium profile column and range.

   @param[in] etf The ETF. May be NULL.
   @param[in] icol Column of the sodium profile.
   @param[in] hs Range to the sodium layer (m).
   @param[in] thresh Tolerance of the range (m).
   @return 1 if etf is not NULL and matches, 0 otherwise.
*/
static int etf_match(etf_t* etf, int icol, real hs, real thresh){
	return (etf&&etf->icol==icol&&fabs(etf->hs-hs)<thresh);
}
/**
   Clear one of etfprep, etfsim, etfsim2 and free it if no other one shares it.

   @param[in,out] powfs The powfs struct of this powfs.
   @param[in,out] petf Pointer to one of the etf members of powfs. Set to NULL.
*/
void etf_release(powfs_t* powfs, etf_t** petf){
	etf_t* etf=*petf;
	*petf=NULL;
	if(etf&&etf!=powfs->etfprep&&etf!=powfs->etfsim&&etf!=powfs->etfsim2){
		etf_free_do(etf);
	}
}
/**
   Compute Elongation Transfer function. An existing ETF is reused if it matches.

   @param[in,out] powfs The powfs struct array. etfprep, etfsim, or etfsim2 is updated.
   @param[in] parms The parameter struct.
   @param[in] ipowfs Index of the powfs.
   @param[in] mode 0: for preparation of matched filter (etfprep). 1: for simulation (etfsim). 2: for simulation, next profile for linear interpolation (etfsim2).
   @param[in] icol Column of the sodium profile to use.
   @param[in] deltah Offset of the sodium layer range (m).
   @param[in] thresh Tolerance of the range (m) to reuse an existing ETF.
*/
void setup_shwfs_etf(powfs_t *powfs, const parms_t *parms, int ipowfs, int mode, int icol, real deltah, real thresh){
	if(!parms->powfs[ipowfs].llt) return;
    etf_t** petf=0;
	const dcell* sodium=powfs[ipowfs].sodium;
	if(mode==0){/*preparation. */
		etf_release(&powfs[ipowfs], &powfs[ipowfs].etfprep);
		if(powfs[ipowfs].sodiumprep){
			dbg("Using sodiumprep for etfprep\n");
			sodium=powfs[ipowfs].sodiumprep;
			petf=&powfs[ipowfs].etfprep;
		} else if(etf_match(powfs[ipowfs].etfsim, icol, parms->powfs[ipowfs].hs+deltah, thresh)){
			powfs[ipowfs].etfprep=powfs[ipowfs].etfsim;
			dbg("Using etfsim as etfprep\n");
		}else{
			petf=&powfs[ipowfs].etfprep;
		}
	} else if(mode==1){/*first pair for interpolation*/
		if(etf_match(powfs[ipowfs].etfsim, icol, parms->powfs[ipowfs].hs+deltah, thresh)){
			dbg2("No need to update etfsim\n");
		} else{
			etf_release(&powfs[ipowfs], &powfs[ipowfs].etfsim);
			if(etf_match(powfs[ipowfs].etfsim2, icol, parms->powfs[ipowfs].hs+deltah, thresh)){
				//reuse etfsim2 as etfsim
				dbg2("reuse etfsim2 as etfsim.\n");
				powfs[ipowfs].etfsim=powfs[ipowfs].etfsim2;
			} else{
				petf=&powfs[ipowfs].etfsim;
			}
		}
	} else if(mode==2){/*second pair for interpolation*/
		if(etf_match(powfs[ipowfs].etfsim2, icol, parms->powfs[ipowfs].hs+deltah, thresh)){
			dbg2("No need to update etfsim2\n");
		} else{
			etf_release(&powfs[ipowfs], &powfs[ipowfs].etfsim2);
			petf=&powfs[ipowfs].etfsim2;
		}
	} else{
		error("Invalid mode=%d\n", mode);
	}
	if(petf){
		//dbg("mketf: powfs %d using column %d with dh=%g\n", ipowfs, icol, deltah);
		*petf=mketf(powfs[ipowfs].dtf, sodium, icol,
					powfs[ipowfs].srot, powfs[ipowfs].srsa,
					parms->powfs[ipowfs].hs+deltah,
					parms->sim.htel, parms->sim.za,	!parms->powfs[ipowfs].llt->na_interp);
	}
}
/**
   Setup CoG NEA for reconstruction.

   @param[in] parms The parameter struct.
   @param[in,out] powfs The powfs struct array. sanea is set.
   @param[in] ipowfs Index of the powfs.
*/
static void
setup_shwfs_cog_nea(const parms_t* parms, powfs_t* powfs, int ipowfs){
	TIC;tic;
	const long nsa=powfs[ipowfs].saloc->nloc;
	const int ntry=500;
	const int dtrat=parms->powfs[ipowfs].dtrat;
	const real pixthetax=parms->powfs[ipowfs].radpixtheta;
	const real pixthetay=parms->powfs[ipowfs].pixtheta;
	const real rne=parms->powfs[ipowfs].rne;
	const real bkgrnd=parms->powfs[ipowfs].bkgrnd*dtrat;
	const real bkgrndc=bkgrnd*parms->powfs[ipowfs].bkgrndc;
	const real cogthres=parms->powfs[ipowfs].cogthres;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	intstat_t* intstat=powfs[ipowfs].intstat;
	rand_t rstat; seed_rand(&rstat, 1);
	if(parms->powfs[ipowfs].type!=WFS_SH){
		error("Only SHWFS is supported\n");
	}
	if(!intstat||!intstat->i0){
		if(!parms->powfs[ipowfs].phyusenea){
			error("powfs[%d].i0 is not available, please enable phyusenea.\n", ipowfs);
		}
	}
	info("Compute NEA in CoG using Monte Carlo simulation with %d trials\n", ntry);
	dcellfree(powfs[ipowfs].sanea);
	powfs[ipowfs].sanea=dcellnew(NY(intstat->i0), 1);

	for(int jwfs=0; jwfs<NX(powfs[ipowfs].sanea); jwfs++){
		//int iwfs=P(parms->powfs[ipowfs].wfs,jwfs);
		real* srot=NULL;
		if(parms->powfs[ipowfs].radpix){
			srot=P(PR(powfs[ipowfs].srot, jwfs, 0));
		}
		dmat** bkgrnd2=powfs[ipowfs].bkgrnd?PCOLR(powfs[ipowfs].bkgrnd, jwfs):NULL;
		dmat** bkgrnd2c=powfs[ipowfs].bkgrndc?PCOLR(powfs[ipowfs].bkgrndc, jwfs):NULL;
		dmat** cogmask=intstat->cogmask?PCOLR(intstat->cogmask, jwfs):NULL;
		P(powfs[ipowfs].sanea, jwfs)=shwfs_cog_nea(PCOL(intstat->i0, jwfs), cogmask, bkgrnd2, bkgrnd2c, srot, nsa,
			cogthres, cogoff, ntry, &rstat, bkgrnd, bkgrndc, rne, pixthetax, pixthetay);
	}

	toc2("setup_shwfs_cog_nea");
}
/**
   Setup the expected sum of the pixels included in CoG for each subaperture
   from i0 with the residual background, to be used as the denominator of CoG
   with sigmatch=0 so that the threshold or mask does not change the gain.

   @param[in] parms The parameter struct.
   @param[in,out] powfs The powfs struct array. intstat->cogsum is set.
   @param[in] ipowfs Index of the powfs.
*/
static void setup_shwfs_cog_sum(const parms_t* parms, powfs_t* powfs, int ipowfs){
	intstat_t* intstat=powfs[ipowfs].intstat;
	if(!intstat||!PN(intstat->i0)){
		warning("powfs%d: i0 is not available. CoG uses the expected signal level as the denominator, so the threshold reduces its gain.\n", ipowfs);
		return;
	}
	const long nsa=NX(intstat->i0);
	const long ncol=NY(intstat->i0);
	const real dtrat=parms->powfs[ipowfs].dtrat;
	const real bkgrnd=parms->powfs[ipowfs].bkgrnd*dtrat;
	const real bkgrndc=bkgrnd*parms->powfs[ipowfs].bkgrndc;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	dfree(intstat->cogsum);
	intstat->cogsum=dnew(nsa, ncol);
	dmat* im=NULL;
	for(long jwfs=0; jwfs<ncol; jwfs++){
		dmat** bkgrnd2=powfs[ipowfs].bkgrnd?PCOLR(powfs[ipowfs].bkgrnd, jwfs):NULL;
		dmat** bkgrnd2c=powfs[ipowfs].bkgrndc?PCOLR(powfs[ipowfs].bkgrndc, jwfs):NULL;
		dmat** cogmask=intstat->cogmask?PCOLR(intstat->cogmask, jwfs):NULL;
		const real cogthres=cogmask?0:parms->powfs[ipowfs].cogthres;
		for(long isa=0; isa<nsa; isa++){
			//mean of the image in simulation with background added and calibrated background removed.
			dcp(&im, P(intstat->i0, isa, jwfs));
			dadds(im, bkgrnd-bkgrndc);
			if(bkgrnd2) dadd(&im, 1, bkgrnd2[isa], 1);
			if(bkgrnd2c) dadd(&im, 1, bkgrnd2c[isa], -1);
			real gtmp[2];
			P(intstat->cogsum, isa, jwfs)=dcog(gtmp, im, 0, 0, cogthres, cogoff, 0, cogmask?cogmask[isa]:NULL);
		}
	}
	dfree(im);
}
/**
   Setup cogmask for CoG calculation.

   @param[in] parms The parameter struct.
   @param[in,out] powfs The powfs struct array. intstat->cogmask is set.
   @param[in] ipowfs Index of the powfs.
*/
static void setup_shwfs_cog_mask(const parms_t* parms, powfs_t* powfs, int ipowfs){
	if(!powfs[ipowfs].intstat || !PN(powfs[ipowfs].intstat->i0)) {
		error("setting up cogmask requires i0 to be available\n");
		return;
	}
	dbg("powfs%d: generating cog_mask\n", ipowfs);
	dcellfree(powfs[ipowfs].intstat->cogmask);
	powfs[ipowfs].intstat->cogmask=shwfs_cog_mask(powfs[ipowfs].intstat->i0, parms->powfs[ipowfs].cogmask);
	if(parms->save.setup){
		writebin(powfs[ipowfs].intstat->cogmask, "powfs%d_cogmask", ipowfs);
	}
}
/**
   Setup gradient offset for CoG so that the CoG of i0 gives zero gradient.

   @param[in] parms The parameter struct.
   @param[in,out] powfs The powfs struct array. gradoff is updated.
   @param[in] ipowfs Index of the powfs.
*/
static void setup_shwfs_cog_gradoff(const parms_t* parms, powfs_t* powfs, int ipowfs){
	if(!powfs[ipowfs].intstat || !PN(powfs[ipowfs].intstat->i0)) {
		error("setting up gradoff requires i0 to be available\n");
		return;
	}
	const long nsa=powfs[ipowfs].saloc->nloc;
	const int nwfs=parms->powfs[ipowfs].nwfs;
	const real pixthetax=parms->powfs[ipowfs].radpixtheta;
	const real pixthetay=parms->powfs[ipowfs].pixtheta;
	const real cogthres=parms->powfs[ipowfs].cogthres;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	intstat_t* intstat=powfs[ipowfs].intstat;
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
		shwfs_cog_gradoff(P(powfs[ipowfs].gradoff, jwfs), PCOLR(intstat->i0, jwfs),
			intstat->cogmask?PCOLR(intstat->cogmask, jwfs):NULL, nsa, cogthres, cogoff, pixthetax, pixthetay);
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
   @param[in] update 0: at setup with the modeled i0. 1: i0 is measured during simulation.
*/
void cog_wrap(const parms_t* parms, powfs_t* powfs, int ipowfs, int update){
	if(parms->powfs[ipowfs].cogmask>0){
		setup_shwfs_cog_mask(parms, powfs, ipowfs);
	}
	if(parms->powfs[ipowfs].cogcalib&&!update){
		setup_shwfs_cog_gradoff(parms, powfs, ipowfs);
	}
	if(parms->powfs[ipowfs].sigmatch==0&&(parms->powfs[ipowfs].cogthres||parms->powfs[ipowfs].cogoff||parms->powfs[ipowfs].cogmask>0)){
		setup_shwfs_cog_sum(parms, powfs, ipowfs);
	}
	if(!parms->powfs[ipowfs].phyusenea){
		setup_shwfs_cog_nea(parms, powfs, ipowfs);
	}
}
/**
   Test the linearity of WFS iwfs by scanning tilt over -2 to 2 pixels along
   x, y, radial and azimuthal directions and computing gradients with the physical
   optics gradient operator. Results are saved to wfslinearity_* files.

   @param[in] parms Simulation parameters.
   @param[in] powfs WFS configuration.
   @param[in] iwfs Index of the WFS.
*/
void wfslinearity(const parms_t* parms, powfs_t* powfs, const int iwfs){
	const int ipowfs=parms->wfs[iwfs].powfs;
	const int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	const int nwvl=parms->powfs[ipowfs].nwvl;
	const long nsa=powfs[ipowfs].saloc->nloc;
	const dmat* wvlwts=parms->wfs[iwfs].wvlwts;
	intstat_t* intstat=powfs[ipowfs].intstat;
	ccell* fotf=PR(intstat->fotf,wfsind,0);
	cmat* fotf2=0;
	ccell* otf=ccellnew(nwvl, 1);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		P(otf,iwvl)=cnew(P(fotf,0)->nx, P(fotf,0)->ny);
	}
	real pixthetax=parms->powfs[ipowfs].radpixtheta;
	real pixthetay=parms->powfs[ipowfs].pixtheta;
	dmat** mtche=NULL;
	if(parms->powfs[ipowfs].phytype_sim==PTYPE_MF){
		mtche=PCOLR(powfs[ipowfs].intstat->mtche, wfsind);
	}
	int nllt=parms->powfs[ipowfs].llt?parms->powfs[ipowfs].llt->nllt:0;
	real* srot=NULL;
		if(nllt){
		srot=P(PR(powfs[ipowfs].srot,wfsind,0));
	}

	const int nsep=41;
	const real dg=0.1;
	real gx=0, gy=0, dgx=0, dgy=0;
	dmat* ints=dnew(powfs[ipowfs].pixpsax, powfs[ipowfs].pixpsay);
	real theta=0, cx=1, sx=0;
	real isep0=-(nsep-1)*0.5;
	dmat* xg=dlinspace(isep0*dg, dg, nsep);
	writebin(xg, "wfslinearity_wfs%d_sep", iwfs);
	dfree(xg);
	dmat* gnfra=0;
	if(srot){
		gnfra=dnew(nsep, nsa*2);
	}
	dmat* gnfxy=dnew(nsep, nsa*2);
	dmat* pgnfxy=gnfxy/*PDMAT*/;
	dmat* pgnfra=gnfra/*PDMAT*/;
	const int ndir=4;
	const char* dirs[]={"x", "y", "r", "a"};
	const char* types[]={"","MF", "CoG", "MAP"};
	if(parms->powfs[ipowfs].mtchcr){
		types[1]="MFC";
	}
	const real cogthres=parms->powfs[ipowfs].cogthres;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	int type=parms->powfs[ipowfs].phytype_sim;
	/*Only tCoG with radial pixels (radpix) gives gradients along r/a. MF and
	  MAP (maxapriori converts back) give gradients along x/y. */
	const int g_ra=(type==2&&parms->powfs[ipowfs].radpix&&srot);
	for(int dir=0; dir<ndir; dir++){
		dzero(gnfra);
		dzero(gnfxy);
		for(long isa=0; isa<nsa; isa++){
			info_progress(isa, nsa);
			if(srot){
				theta=srot[isa];
				cx=cos(theta);
				sx=sin(theta);
			}
			switch(dir){
			case 0://x
				dgx=dg*pixthetax;
				dgy=0;
				break;
			case 1://y
				dgx=0;
				dgy=dg*pixthetay;
				break;
			case 2://r
				dgx=cx*dg*pixthetax;
				dgy=sx*dg*pixthetax;
				break;
			case 3://a
				dgx=-sx*dg*pixthetay;
				dgy=cx*dg*pixthetay;
				break;
			default:
				error("Invalid dir\n");
			}
			for(int isep=0; isep<nsep; isep++){
				gx=dgx*(isep+isep0);
				gy=dgy*(isep+isep0);
				dzero(ints);


				for(int iwvl=0; iwvl<nwvl; iwvl++){
					real wvlsig=P(wvlwts,iwvl)*parms->wfs[iwfs].siglev*parms->powfs[ipowfs].dtrat;
					dspcell* psi=powfs[ipowfs].dtf[iwvl].si/*PDSPCELL*/;
					dsp* sis=PR(psi, isa, wfsind);
					real wvl=P(parms->powfs[ipowfs].wvl,iwvl);
					real dtheta1=powfs[ipowfs].pts->nxsa*powfs[ipowfs].pts->dx*parms->powfs[ipowfs].embfac/wvl;
					fotf2=P(fotf,isa,iwvl);
					ctilt2(P(otf,iwvl), fotf2, gx*dtheta1, gy*dtheta1, 0);
					cfft2(P(otf,iwvl), 1);
					dspmulcreal(P(ints), sis, P(P(otf,iwvl)), wvlsig);
				}
				//draw("ints", (plot_data){.image=ints}, (plot_opts){.title="ints", .xlabel="x", .ylabel="y"}, "ints"); PAUSE;
				real g[3]={0,0,0};
				//notice that all the following gives gradients in x/y coord only.
				switch(type){
				case 0://no-op
					break;
				case 1:{/*(constraint) Matched filter give gradients along x/y*/
					dmulvec(g, mtche[isa], P(ints), 1.);
				}
					  break;
				case 2:{/*tCoG gives gradients along r/a with radpix, otherwise along x/y*/
					dcog(g, ints, 0., 0.,cogthres, cogoff, 0, NULL);
					g[0]*=pixthetax;
					g[1]*=pixthetay;
				}
					  break;
				case 3:{/*MAP gives gradient along x/y*/
					g[0]=gx+pixthetax*0.1;
					g[1]=gy+pixthetay*0.1;
					g[2]=1;
					maxapriori(g, ints, parms, powfs, iwfs, isa, 1, 0, 1);
				}
					  break;
				default:
					error("Invalid");
				}
				if(!g_ra){
					P(pgnfxy, isep, isa)=g[0]/pixthetax;
					P(pgnfxy, isep, isa+nsa)=g[1]/pixthetay;

					if(srot){/*obtain gradients in r/a coord*/
						P(pgnfra, isep, isa)=(g[0]*cx+g[1]*sx)/pixthetax;
						P(pgnfra, isep, isa+nsa)=(-g[0]*sx+g[1]*cx)/pixthetay;
					}
				} else{
					P(pgnfra, isep, isa)=g[0]/pixthetax;
					P(pgnfra, isep, isa+nsa)=g[1]/pixthetay;
					P(pgnfxy, isep, isa)=(g[0]*cx-g[1]*sx)/pixthetax;
					P(pgnfxy, isep, isa+nsa)=(g[0]*sx+g[1]*cx)/pixthetay;
				}
			}
		}/*for isa*/
		writebin(gnfxy, "wfslinearity_xy_wfs%d_%s_%s", iwfs, types[type], dirs[dir]);
		if(srot){
			writebin(gnfra, "wfslinearity_ra_wfs%d_%s_%s", iwfs, types[type], dirs[dir]);
		}
	}
	dfree(gnfxy);
	dfree(gnfra);
	dfree(ints);
	ccellfree(otf);
}
/**
   Compute spherical aberration in LGS WFS gradients for all sodium profile columns. Results are saved to
   rmod_mf and rmod_cg.

   Notice that powfs[ipowfs].intstat->mtche, i0 and i0sum are freed and set to NULL, and the elongation
   transfer function is overwritten.

   @param[in] parms Simulation parameters.
   @param[in,out] powfs WFS configuration.
   @param[in] recon Reconstructor.
   @param[in] iwfs Index of the WFS.
*/
void lgs_wfs_sph_psd(const parms_t* parms, powfs_t* powfs, recon_t* recon, const int iwfs){
	int ipowfs=parms->wfs[iwfs].powfs;
	/*First save matched filter and i0*/
	dcell* mtche=powfs[ipowfs].intstat->mtche;
	dcell* i0=powfs[ipowfs].intstat->i0;
	dmat* i0sum=powfs[ipowfs].intstat->i0sum;
	powfs[ipowfs].intstat->mtche=0;
	powfs[ipowfs].intstat->i0=0;
	powfs[ipowfs].intstat->i0sum=0;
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
		P(PR(powfs[ipowfs].srot,wfsind,0)):NULL;
	const real cogthres=parms->powfs[ipowfs].cogthres;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	for(int icol=0; icol<ncol; icol+=dtrat){
		setup_shwfs_etf(powfs, parms, ipowfs, 0, icol, 0, 0);
		dcell *i0_new=0;

		gensei(&i0_new, NULL, NULL, NULL,
			powfs[ipowfs].intstat->sepsf, powfs[ipowfs].dtf, powfs[ipowfs].etfprep,
			powfs[ipowfs].saa, parms->powfs[ipowfs].radgx?powfs[ipowfs].srot:NULL,
			parms->powfs[ipowfs].siglevs, parms->wfs[iwfs].wvlwts, NULL,
			parms->powfs[ipowfs].i0scale, parms->powfs[ipowfs].mtchstc);

		//writebin(i0_new, "i0_%d", icol);
		for(long isa=0; isa<nsa; isa++){
			real geach[3]={0,0,1};
			dmulvec(geach, P(mtche,isa), P(P(i0_new,isa)), 1);
			if(parms->powfs[ipowfs].sigmatch){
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
typedef struct{
	const parms_t* parms;
	const powfs_t* powfs;
	const dmat* ints;
	ccell* fotf;
	ccell* otf;//temporary.
	real bkgrnd;
	real rne;
	int noisy;
	int iwfs;
	long isa;
}mapdata_t;
/**
   The function to evaluate the result at x.

   @param[in] x Parameters: gradient along x and y (rad) and intensity scaling.
   @param[in,out] pinfo Data (mapdata_t*); info->otf is allocated if NULL.
   @return Sum of squared difference between measured and modeled images, weighted by the noise
   variance if info->noisy is set.
*/
static real mapfun(const real* x, void* pinfo){
	mapdata_t* info=(mapdata_t*)pinfo;
	const dmat* ints=info->ints;
	ccell* fotf=info->fotf;
	ccell* otf=info->otf;
	const parms_t* parms=info->parms;
	const powfs_t* powfs=info->powfs;
	int iwfs=info->iwfs;
	int ipowfs=parms->wfs[iwfs].powfs;
	int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	long isa=info->isa;
	int nwvl=(int)NY(fotf);
	if(!otf){
		info->otf=ccellnew(nwvl, 1);
		for(int iwvl=0; iwvl<nwvl; iwvl++){
			P(info->otf,iwvl)=cnew(P(info->fotf,0)->nx, P(info->fotf,0)->ny);
			//cfft2plan(P(info->otf,iwvl), 1);
			//cfft2plan(P(info->otf,iwvl), -1);
		}
		otf=info->otf;
	}
	dmat* ints2=dnew(NX(ints), NY(ints));
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		real wvlsig=P(parms->wfs[iwfs].wvlwts,iwvl)
			*parms->wfs[iwfs].siglev*parms->powfs[ipowfs].dtrat;
		dspcell* psi=powfs[ipowfs].dtf[iwvl].si/*PDSPCELL*/;
		int idtf=NY(powfs[ipowfs].dtf[iwvl].si)>1?wfsind:0;
		long idtfsa=NX(powfs[ipowfs].dtf[iwvl].si)>1?isa:0;
		dsp* sis=P(psi, idtfsa, idtf);
		real wvl=P(parms->powfs[ipowfs].wvl,iwvl);
		real dtheta1=powfs[ipowfs].pts->nxsa*powfs[ipowfs].pts->dx*parms->powfs[ipowfs].embfac/wvl;
		ctilt2(P(info->otf,iwvl), P(info->fotf,isa,iwvl), x[0]*dtheta1, x[1]*dtheta1, 0);
		cfft2(P(info->otf,iwvl), 1);
		dspmulcreal(P(ints2), sis, P(P(info->otf,iwvl)), wvlsig*x[2]);
	}

	real sigma=0;
	if(info->noisy){
		real noise=info->rne*info->rne+info->bkgrnd;
		for(int i=0; i<NX(ints)*NY(ints); i++){
			sigma+=pow(P(ints,i)-P(ints2,i), 2)/(P(ints2,i)+noise);
		}
	} else{
		for(int i=0; i<NX(ints)*NY(ints); i++){
			sigma+=pow(P(ints,i)-P(ints2,i), 2);
		}
	}
	/*dbg("Map fun called with [%g %g] %g, sigma=%g. noisy=%d\n", x[0], x[1], x[2], sigma, info->noisy);*/
	dfree(ints2);
	return sigma;
}
/**
   Implements MAP tracking algorithm. The polar coordinate is implicitly taken care of in mapfun

   @param[in,out] g Gradient along x and y (rad) and intensity scaling. The input is the initial guess.
   @param[in] ints Subaperture image.
   @param[in] parms Simulation parameters.
   @param[in] powfs WFS configuration.
   @param[in] iwfs Index of the WFS.
   @param[in] isa Index of the subaperture.
   @param[in] noisy Weight the error by noise variance if set.
   @param[in] bkgrnd Background level.
   @param[in] rne Read out noise.
*/
void maxapriori(real* g, const dmat* ints, const parms_t* parms,
	const powfs_t* powfs, int iwfs, long isa, int noisy,
	real bkgrnd, real rne){
	int ipowfs=parms->wfs[iwfs].powfs;
	int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	real pixthetax=parms->powfs[ipowfs].radpixtheta;
	real pixthetay=parms->powfs[ipowfs].pixtheta;
	intstat_t* intstat=powfs[ipowfs].intstat;
	ccell* fotf=PR(intstat->fotf,wfsind,0);
	mapdata_t data={parms, powfs, ints, fotf, NULL, bkgrnd, rne, noisy, iwfs, isa};
	//info2("isa %d: %.4e %.4e %.2f", isa, g[0], g[1], g[2]);
	int ncall=dminsearch(g, 3, MIN(pixthetax, pixthetay)*1e-2, 5000, mapfun, &data);
	ccellfree(data.otf);
	/* convert to native format along x/y or r/a to check for overflow*/
	if(parms->powfs[ipowfs].radpix){
		real theta=P(PR(powfs[ipowfs].srot,wfsind,0),isa);
		real cx=cos(theta);
		real sx=sin(theta);
		real tmp=g[0]*cx+g[1]*sx;
		g[1]=-g[0]*sx+g[1]*cx;
		g[0]=tmp;
	}
	real gx=g[0]/pixthetax*2./NX(ints);
	real gy=g[1]/pixthetay*2./NY(ints);
	if(fabs(gx)>0.55||fabs(gy)>0.55){
		warning("sa %4ld iter %3d: wrapped: gx=%6.3f, gy=%6.3f ==> ", isa, ncall, gx, gy);
		gx=gx-floor(gx+0.5);
		gy=gy-floor(gy+0.5);
		warning("gx=%6.3f, gy=%6.3f\n", gx, gy);
		g[0]=pixthetax*NX(ints)/2*gx;
		g[1]=pixthetay*NY(ints)/2*gy;
	}
	//info2("==> %.4e %.4e %.2f after %d iter\n", g[0], g[1], g[2], ncall);
	if(parms->powfs[ipowfs].radpix){
		real theta=P(PR(powfs[ipowfs].srot, wfsind,0),isa);
		real cx=cos(theta);
		real sx=sin(theta);
		real tmp=g[0]*cx-g[1]*sx;
		g[1]=g[0]*sx+g[1]*cx;
		g[0]=tmp;
	}
}
/**
   Calculate gradients using current specified algorithm

   @param[in,out] pgrad Gradients (rad); allocated if NULL. Values of vignetted subapertures are not updated.
   The input is used as initial guess for MAP.
   @param[in] ints Subaperture images.
   @param[in] parms Simulation parameters.
   @param[in] powfs WFS configuration.
   @param[in] iwfs Index of the WFS.
   @param[in] phytype The gradient algorithm (PTYPE_*).
*/
void shwfs_grad(dmat** pgrad, dmat* ints[], const parms_t* parms, const powfs_t* powfs, const int iwfs, const int phytype){
	const int ipowfs=parms->wfs[iwfs].powfs;
	const long nsa=powfs[ipowfs].saloc->nloc;
	const real rne=parms->powfs[ipowfs].rne;
	const real bkgrnd=parms->powfs[ipowfs].bkgrnd*parms->powfs[ipowfs].dtrat;
	const int wfsind=(int)P(parms->powfs[ipowfs].wfsind,iwfs);
	const dmat *saa=PR(powfs[ipowfs].saa, wfsind);
	const real saat=parms->powfs[ipowfs].saat;
	dmat** mtche=NULL;
	real* i0sum=NULL;
	real i0sumg=0;
	dmat** cogmask=NULL;
	if(phytype==PTYPE_MF){
		mtche=&PR(powfs[ipowfs].intstat->mtche, 0, wfsind);
	}
	if(powfs[ipowfs].intstat&&powfs[ipowfs].intstat->i0sum){
		i0sum=&PR(powfs[ipowfs].intstat->i0sum, 0, wfsind);
		i0sumg=PR(powfs[ipowfs].intstat->i0sumsum, wfsind, 0);
	}
	if(phytype==PTYPE_COG && powfs[ipowfs].intstat){
		if(powfs[ipowfs].intstat->cogmask){
			cogmask=&PR(powfs[ipowfs].intstat->cogmask, 0, wfsind);
		}
		if(powfs[ipowfs].intstat->cogsum){//sum of i0 included in CoG
			i0sum=&PR(powfs[ipowfs].intstat->cogsum, 0, wfsind);
		}
	}
	const real* srot=(parms->powfs[ipowfs].radpix)?PR(powfs[ipowfs].srot, wfsind, 0)->p:NULL;
	const real pixthetax=parms->powfs[ipowfs].radpixtheta;
	const real pixthetay=parms->powfs[ipowfs].pixtheta;
	/*output directly to simu->gradcl. replace */
	if(!*pgrad){
		*pgrad=dnew(nsa*2, 1);
	}
	real* pgradx=P(*pgrad);
	real* pgrady=pgradx+nsa;
	real i1sum=0;
	dmat* corr=0;
	/**
	   note on powfs.sigmatch:
	   0: Does not normalize measurement by intensity (linear)
	   1: normalize measurement per subaperture by intensity
	   2: normalize measurement globally for all subapertures
	 */
	const real cogthres=cogmask?0:parms->powfs[ipowfs].cogthres;
	const real cogoff=parms->powfs[ipowfs].cogoff;
	if(parms->powfs[ipowfs].sigmatch==2){
		for(long isa=0; isa<nsa; isa++){
			if(phytype==PTYPE_COG){//only pixels included in CoG
				real gtmp[2];
				i1sum+=dcog(gtmp, ints[isa], 0, 0, cogthres, cogoff, 0, cogmask?cogmask[isa]:NULL);
			}else{
				i1sum+=dsum(ints[isa]);
			}
		}
	}
	//sigtot: expected total signal level for full subapertures
	real sigtot=NAN;
	switch(parms->powfs[ipowfs].sigmatch){
	case 0:
		sigtot=parms->wfs[iwfs].siglev*parms->powfs[ipowfs].dtrat;
		break;
	case 2:
		sigtot=i1sum/PR(powfs[ipowfs].saasum, wfsind);
		break;
	}
	for(long isa=0; isa<nsa; isa++){
		real geach[3]={0,0,1};
		if(P(saa,isa)<saat) continue; //do not compute gradients for vignetted subapertures
		switch(phytype){
		case PTYPE_MF:{//matched filter
			real scale=1.;
			switch(parms->powfs[ipowfs].sigmatch){
			case 0://no normalization
				break;
			case 1://match per subaperture
				scale=i0sum[isa]/dsum(ints[isa]);
				//This happens for za=60, 75p profile randomly
				//limit maximum scaling (randomly extremely low signal level)
				if(scale <= 0 || scale>10 || !isfinite(scale)) scale=1;
				break;
			case 2://match globally.
				scale=i0sumg/i1sum;
				break;
			}
			dmulvec(geach, mtche[isa], P(ints[isa]), scale);
		}
			  break;
		case PTYPE_COG:{//CoG
			real sumi=0;
			switch(parms->powfs[ipowfs].sigmatch){
			case 0://normalization use model intensity (linear model)
				if(i0sum){
					sumi=i0sum[isa];
				} else{
					sumi=sigtot*P(saa,isa);
				}
				break;
			case 1://normalization use current intensity (usual method, non-linear)
				break;
			case 2://normalized use scaled current intensity (non-linear)
				sumi=sigtot*P(saa,isa);
				break;
			}
			dcog(geach, ints[isa], 0., 0., cogthres, cogoff, sumi, cogmask?cogmask[isa]:NULL);
			geach[0]*=pixthetax;
			geach[1]*=pixthetay;
		}
			  break;
		case PTYPE_MAP:{//MAP: (to be removed. This algorithm is not very useful.)
			geach[0]=pgradx[isa];//warm restart
			geach[1]=pgrady[isa];
			maxapriori(geach, ints[isa], parms, powfs, iwfs, isa, 1, bkgrnd, rne);
		}
			  break;
		case PTYPE_CORR:{//Correlation. Peak first.
			dcorr(&corr, ints[isa], PR(powfs[ipowfs].intstat->i0, isa, wfsind));
			dpara3(geach, corr);
			if((fabs(geach[0])+fabs(geach[1]))>powfs[ipowfs].pixpsax){
				warning_once("wfs %d, subaperture %ld has incorrect gradient measurement\n", iwfs, isa);
				geach[0]=0;
				geach[1]=0;
			}
			geach[0]*=pixthetax;
			geach[1]*=pixthetay;
		}
			  break;
		case PTYPE_CORRS:{//Correlation. Sum first (to be removed. Not working well)
			dcorr(&corr, ints[isa], PR(powfs[ipowfs].intstat->i0, isa, wfsind));
			parabolic_peak_sum(geach, corr, 5);
			geach[0]*=pixthetax;
			geach[1]*=pixthetay;
		}
			  break;
		default:
			error("Invalid");
		}
		if(phytype!=PTYPE_MF&&srot){//Matched filter already contains the rotation.
			real theta=srot[isa];
			real cx=cos(theta);
			real sx=sin(theta);
			real tmp=geach[0]*cx-geach[1]*sx;
			geach[1]=geach[0]*sx+geach[1]*cx;
			geach[0]=tmp;
		}
		pgradx[isa]=geach[0];
		pgrady[isa]=geach[1];
	}//for isa
	dfree(corr);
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
