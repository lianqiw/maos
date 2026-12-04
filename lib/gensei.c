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
#include <unistd.h>
#include "gensei.h"
#include "genotf.h"
/**
   see genseotf. Check whether cells are different.

   @param[in] opdbias Cell array to check. May be NULL.
   @return 1 if all cells are similar to the first one (or opdbias is NULL), otherwise the number of cells.
*/
static int count_unique(const dcell* opdbias){
	if(!opdbias) return 1;
	for(int iwfs=1; iwfs<PN(opdbias); iwfs++){
		real diff=dreldiff(P(opdbias, 0), P(opdbias, iwfs));
		if(diff>0.005){
			dbg("opdbias[%d] is different from opdbias[0] by %g.\n", iwfs, diff);
			return (int)PN(opdbias);
		}
	}
	return 1;
}
/**
   Generates short exposure OTF for each unique opdbias/amp and wavelength by calling genotf().

   @param[in] pts Subaperture low left coordinate.
   @param[in] amp Amplitude map. Can be dcell or dmat.
   @param[in] opdbias OPD bias for otf. May be NULL.
   @param[in] saa List of subaperture area. Can be dcell or dmat.
   @param[in] wvl List of wavelength (m).
   @param[in] r0 Fried parameter (m).
   @param[in] L0 Outer scale (m).
   @param[in] embfac Embedding factor, normally 2.
   @return Newly allocated notf*nwvl cell of OTFs. The caller frees it.
*/
static cccell* genseotf_do(const pts_t* pts, const cell* amp, const dcell* opdbias, const cell* saa, const dmat* wvl,
	real r0, real L0, int embfac){

	/*create a grid representing a sub-aperture. */
	loc_t* loc=mksqloc_auto(pts->nxsa, pts->nxsa, pts->dx, pts->dy);
	/*The embeding factor for embedding the aperture */
	const long npsfx=pts->nxsa*embfac;
	const long npsfy=pts->nysa*embfac;
	const int nwvl=(int)PN(wvl);
	const long nsa=pts->nsa;

	int notf=count_unique(opdbias);
	int notf2=iscell(amp)?count_unique((dcell*)amp):1;
	if(notf==1&&notf2!=1){
		notf=notf2;
	} else if(notf2!=1&&notf!=notf2){
		error("Mismatch for notf: %d vs %d\n", notf, notf2);
	}
	cccell* otf=cccellnew(notf, nwvl);

	info("There is %s bias. notf=%d.\n", opdbias?"NCPA":"no", notf);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		for(int iotf=0; iotf<notf; iotf++){
			dmat* opdi=opdbias?P(opdbias, iotf):NULL;
			real thres=opdi?1:(1-1e-10);
			const dmat* ampi=dmat_cast(iscell(amp)?PR(amp, iotf, 1):amp);
			const dmat* saai=dmat_cast(iscell(saa)?PR(saa, iotf, 1):saa);
			//OTFs are always generated with native sampling. It is upsampled at gensepsf if necessary.
			genotf(&P(otf, iotf, iwvl), loc, ampi, opdi, saai,
				thres, P(wvl, iwvl), NULL, r0, L0, npsfx, npsfy, nsa, 1);
		}
	}/*iwvl */
	locfree(loc);
	return otf;
}
/**
   Generates short exposure OTF by calling genotf() with p/t/t removal set.
   The result is cached in the SEOTF folder.

   @param[in] pts subaperture low left coordinate
   @param[in] amp_ amplitude map. can be dcell or dmat
   @param[in] opdbias opd bias for otf.
   @param[in] saa_ list of subaperture area, can be dcell or dmat
   @param[in] wvl list of wavelength
   @param[in] r0 Fried parameter
   @param[in] L0 Outer scale
   @param[in] embfac Embedding factor, normally 2
   @return Newly allocated notf*nwvl cell of OTFs. The caller frees it.
*/
cccell* genseotf(const pts_t* pts, const_anyarray amp_, const dcell* opdbias, const_anyarray saa_, const dmat* wvl,
	const real r0, const real L0, const int embfac){
	uint32_t key=0;
	const cell *amp=amp_.c;
	const cell *saa=saa_.c;
	if(amp){
		key=cellhash(amp, key);
	}
	if(wvl){
		key=cellhash(wvl, key);
	}
	if(opdbias){
		key=cellhash(opdbias, key);
	}
	char fnotf[PATH_MAX];
	snprintf(fnotf, sizeof(fnotf), "SEOTF/SEOTF_r0_%g_L0%g_dsa%g_nsa%ld_dxi%g_em%d%s_%u_v4", //v4: inverted opdbias sign to agree with simulation
		r0, L0, pts->dsa, pts->nsa, 1./pts->dx, embfac, opdbias?"_ncpa":"", key);
	cccell *otf=0;

	CACHE_FILE(otf, fnotf, cccellread, 
		({otf=genseotf_do(pts, amp, opdbias, saa, wvl, r0, L0, embfac);}),
		writebin);
	return otf;
}
/**
   Upsample the otf in to out while preserving the PSF sampling. It changes the sampling of OTF.
   Do not use this if the sampling of OTFs are needed to be preserved.
 */
/*void otf_upsample(cmat* out, const cmat* in){
	if(NX(in)==NX(out)&&NY(in)==NY(out)){
		ccp(&out, in);
	} else{
		cmat* temp=0;
		ccp(&temp, in);
		cfft2(temp, -1);
		cscale(temp, 1./(NX(in)*NY(in)));
		czero(out);
		ccpcorner(out, temp, C_FULL);
		cfft2(out, 1);
		cfree(temp);
	}
}*/
/**
   Createing subaperture short exposure PSF from the tip/tilt removed turbulence
   OTF and uplink OTF. Not including detector or elongation characteristics.  
   otfs and lotf must have the same sampling, but may have different dimension.
   Assumes that the otfs have peak in center.

   @param[in,out] psepsfs PSF. The sampling depends on sampling of OTF and notfx. Initialized if NULL;
   otherwise each PSF is reallocated.
   @param[in] otfs OTFs of down link
   @param[in] lotf OTFs of uplink, optional
   @param[in] saa_ subaperture area, optional
   @param[in] wvl wavelength
   @param[in] npsfx PSF x dimension. optional. If specified, the psf will be padded by 0 or truncated
   @param[in] npsfy PSF y dimension. optional. If specified, the psf will be padded by 0 or truncated
*/
void gensepsf(dccell** psepsfs, const cccell* otfs, const cccell* lotf, const_anyarray saa_, const dmat* wvl,
	long npsfx, long npsfy){
	const int nwvl=(int)PN(wvl);
	const long nsa=NX(P(otfs, 0, 0));
	const int nlotf=lotf?(int)NX(lotf):0;
	int nsepsf=(int)NX(otfs);
	if(nlotf>1){
		if(nsepsf==1){
			nsepsf=nlotf;
		} else if(nsepsf!=nlotf){
			error("mismatch: notf is %d, lotf is %d\n", nsepsf, nlotf);
			return;
		}
	}
	cellinit((cell**)psepsfs, nsepsf, nwvl);
	dccell* sepsfs=*psepsfs;
	long notfx=NX(P(P(otfs, 0), 0));
	long notfy=NY(P(P(otfs, 0), 0));
	if(!npsfx) npsfx=notfx;
	if(!npsfy) npsfy=notfy;
	dmat *sepsftmp=0;
	const cell *saa=saa_.c;
	for(int isepsf=0; isepsf<nsepsf; isepsf++){
		const dmat* saai=saa?dmat_cast(iscell(saa)?PR(saa, isepsf, 1):saa):NULL;
		for(int iwvl=0; iwvl<nwvl; iwvl++){
			P(sepsfs, isepsf, iwvl)=dcellnew_same(nsa, 1, npsfx, npsfy);
			const ccell* otf=PR(otfs, isepsf, iwvl);
			cmat* sepsf=cnew(notfx, notfy);
			cmat* lotfi=0;
			//OTFs peak in center.
			//2022-04-01: do not upsample OTF, crop instead to preserve the sampling.
			if(nlotf){
				cmat* lotfi2=P(PR(lotf, isepsf, iwvl), 0);
				if(NX(lotfi2)!=notfx||NY(lotfi2)!=notfy){
					lotfi=cnew(notfx, notfy);
					//otf_upsample(lotfi, lotfi2);//old way, wrong, perturbs otf sampling
					cembed(lotfi, lotfi2, 0);//OTF sampling.
				} else{
					lotfi=cref(lotfi2);
				}
			}
			for(long isa=0; isa<nsa; isa++){
				real norm=(saai?P(saai, isa):1)/((real)(notfx*notfy));
				if(P(otf, isa, 0)){
					//otf_upsample(sepsf, P(otf, isa, 0));//old way, wrong, perturbs otf sampling
					cembed(sepsf, P(otf, isa, 0), 0);
				} else{
					czero(sepsf);
				}
				if(lotfi){
					ccwmc(sepsf, lotfi);//use conjugate to match simulation.
				}
				cfftshift(sepsf); /*peak now in corner. */
				cfft2(sepsf, 1);   /*turn to psf. FFT 1th */
				cfftshift(sepsf); /*psf with peak in center */
				if(notfx==npsfx && notfy==npsfy){
					creal_to(&P(P(sepsfs, isepsf, iwvl), isa, 0), 0, sepsf, norm);/*copy to output. */
				}else{
					creal_to(&sepsftmp, 0, sepsf, norm);/*copy to output. */
					dembed(P(P(sepsfs, isepsf, iwvl), isa, 0), sepsftmp, 0);
				}
			}
			cfree(sepsf);
			cfree(lotfi);
		}
	}
	dfree(sepsftmp);
}
/**
   generate subaperture short exposure average pixel intensities sampled on
   detector from short expsoure PSF, the elongation transfer function of the
   sodium layer, and the detector transfer function.

   @param[in,out] pi0 If not NULL, the nsa*ni0 average pixel intensities. Reallocated if NULL or
   mismatch in size; otherwise zeroed and recomputed.
   @param[in,out] pgx If not NULL, derivative of i0 along x (or radial direction if gxyrot is set). Same handling as pi0.
   @param[in,out] pgy If not NULL, derivative of i0 along y (or azimuthal direction if gxyrot is set). Same handling as pi0.
   @param[in,out] pfotf If not NULL, the existing content is freed and replaced by the newly allocated
   OTF (including elongation) of each subaperture and wavelength.
   @param[in] sepsfs Short exposure PSF, from gensepsf().
   @param[in] dtf Detector transfer function, one per wavelength.
   @param[in] etf Elongation transfer function, one per wavelength. NULL for none.
   @param[in] saa Subaperture area. Used when i0scale is set.
   @param[in] gxyrot If not NULL, angle (radian) of each subaperture to compute the derivative in rotated coordinate.
   @param[in] siglev Signal level.
   @param[in] wvlwts Wavelength weights.
   @param[in] goff If not NULL, gradient offset (radian) to shift the PSF by.
   @param[in] i0scale Whether to scale i0 to match the subaperture area.
   @param[in] shift2center Whether to shift the PSF to be centered. Cannot be used with goff.
*/
void gensei(dcell** pi0, dcell** pgx, dcell** pgy, cccell** pfotf,
	const dccell* sepsfs, const dtf_t* dtf, const etf_t* etf, const dcell* saa,
	const dcell* gxyrot, const dmat* siglev, const dmat* wvlwts, const dcell* goff,
	int i0scale, int shift2center
){
	if(!sepsfs||!dtf){
		error("sepsfs and dtf must be set\n");
		return;
	}
	if(shift2center&&goff){
		error("cannot specify both goff and shift2center\n");
		return;
	}
	const long notfx=NX(P(P(sepsfs, 0, 0), 0, 0));
	const long notfy=NY(P(P(sepsfs, 0, 0), 0, 0));
	const int nwvl=(int)NY(sepsfs);
	const long nsa=NX(P(sepsfs, 0, 0));
	const int nllt=etf?(int)NY(etf[0].etf):0;
	if(etf&&nsa!=NX(etf[0].etf)){
		error("mismatch: nsa=%ld, etf is %ldx%ld\n", nsa, NX(etf[0].etf), NY(etf[0].etf));
		return;
	}

	/**
	   ni0 may be greater than 1 in the following two cases
	   1) multiple LLT
	   2) different signal level or wvlwts
	   3) powfs[ipowfs].bkgrnd contains rayleigh scatter bkgrnd for each wfs in this powfs.
	*/
	int ni0=(int)MAX(NX(sepsfs), nllt);
	if(NY(wvlwts)>1){
		if(ni0==1){
			ni0=(int)NY(wvlwts);
		} else if(ni0!=NY(wvlwts)){
			error("Mismatch: ni0=%d, wvlwts is %ldx%ld\n", ni0, NX(wvlwts), NY(wvlwts));
			return;
		}
	}
	if(PN(siglev)>1){
		if(ni0==1){
			ni0=(int)PN(siglev);
		} else if(ni0!=PN(siglev)){
			error("Mismatch: ni0=%d, siglev is %ldx1\n", ni0, PN(siglev));
			return;
		}
	}
	if(goff&&PN(goff)>1){
		if(ni0==1){
			ni0=(int)PN(goff);
		} else if(ni0!=PN(goff)){
			error("Mismatch: ni0=%d, goff is %ldx1\n", ni0, NX(goff));
			return;
		}
	}
	//dbg("number of i0 is %d\n", ni0);

	const long pixpsax=dtf[0].pixpsax;
	const long pixpsay=dtf[0].pixpsay;
	if(pi0){
		if(!*pi0 || NX(*pi0)!=nsa||NY(*pi0)!=ni0){
			dcellfree(*pi0);
			*pi0=dcellnew_same(nsa, ni0, pixpsax, pixpsay);
		} else{
			dcellzero(*pi0);
		}
	}
	if(pgx){
		if(!*pgx || NX(*pgx)!=nsa||NY(*pgx)!=ni0){
			dcellfree(*pgx);
			*pgx=dcellnew_same(nsa, ni0, pixpsax, pixpsay);
		} else{
			dcellzero(*pgx);
		}
	}
	if(pgy){
		if(!*pgy || NX(*pgy)!=nsa||NY(*pgy)!=ni0){
			dcellfree(*pgy);
			*pgy=dcellnew_same(nsa, ni0, pixpsax, pixpsay);
		} else{
			dcellzero(*pgy);
		}
	}
	if(pfotf){
		cellfree(*pfotf);
		*pfotf=cccellnew(ni0, 1);
		for(int i=0; i<ni0; i++){
			P(*pfotf, i)=ccellnew(nsa, nwvl);
		}
	}
	dcell* i0=pi0?*pi0:0;
	dcell* gx=pgx?*pgx:0;
	dcell* gy=pgy?*pgy:0;

	/*
	  Notice, the generation of shifted i0s are not accurate
	  because the PSF is not enough to cover the size.
	  Disable the computation.
	*/

	if(i0scale){
		warning("i0 is scaled to match sa area\n");
	}

	for(int iwvl=0; iwvl<nwvl; iwvl++){
		const comp* Ux=P(dtf[iwvl].Ux);
		const comp* Uy=P(dtf[iwvl].Uy);
		const real norm=1./(real)(notfx*notfy);
		const ccell* petf=etf?etf[iwvl].etf:0;
		for(int ii0=0; ii0<ni0; ii0++){
			real wvlsig=PR(wvlwts, iwvl, ii0)*PR(siglev, ii0, 0);

			dcell* psepsf=PR(sepsfs, ii0, iwvl);
			real* angles=(gxyrot)?P(PR(gxyrot, ii0, 0)):0;
			ccell* se_cache=ccellnew_same(2, MAXTHREAD, notfx, notfy);

OMP_FOR(NTHREAD)
			for(long isa=0; isa<nsa; isa++){
				int ith=0;
				/*loaded psepsf. sum to 1 for full sa. peak in center */
				dmat* sepsfi=P(psepsf, isa, 0);
#if DEBUG				
				if(dsum(sepsfi)>1.1){
					error("Short exposure PSF has wrong scaling. It should total to <=1\n");
				}
#endif				
#ifdef _OPENMP
				ith=omp_get_thread_num();
#endif
#define seotfj P(se_cache,0,ith)
#define seotfk P(se_cache,1,ith)
				/*if(!seotfk){
					seotfk=cnew(notfx, notfy);
				}*/
				dmat* nominal=NULL;
				dsp* si=NULL;
				if(!etf){
					nominal=PR(dtf[iwvl].nominal, isa, ii0);
				}
				si=PR(dtf[iwvl].si, isa, ii0);
				real pgrad[2]={0,0};

				if(goff){//convert goff in radian to sepsf pixel unit.
					pgrad[0]=-P(PR(goff, ii0, 0), isa)/dtf[iwvl].dtheta;//PSF sampling of this wavelength
					pgrad[1]=-P(PR(goff, ii0, 0), isa+nsa)/dtf[iwvl].dtheta;
				} else if(shift2center){
					/*Forst psf to be centered. */
					real pmax=dmax(sepsfi);
					dcog(pgrad, sepsfi, 0.5, 0.5, 0.1*pmax, 0.2*pmax, 0, NULL);
				}

				/*C_ABS causes sum of PSF to increase when there are negative values. Switch to literal copy.*/
				cembedd(seotfk, sepsfi, 0);
				cfftshift(seotfk);/*PSF, peak in corner; */
				cfft2(seotfk, -1);/*turn to OTF, peak in corner, max is 1 */
				cscale(seotfk, norm);/*normalized so that after fft, psf sum to 1*/
				if(pgrad[0]||pgrad[1]){
					ctilt(seotfk, -pgrad[0], -pgrad[1], 0);
				}
				if(petf){/*elongation. */
					ccwm(seotfk, PR(petf, isa, ii0));
				}else if(nominal){//nominal is fused into etf.
					ccwmd(seotfk, nominal);
				}
				ccp(&seotfj, seotfk);/*save for later use*/
				if(pfotf){
					ccp(&P(P(*pfotf, ii0), isa, iwvl), seotfk);
				}
				cfft2(seotfk, 1);/*PSF with peak in center. sum to (pixtheta/dtheta)^2 due to nominal.*/
				/*no need fftshift because nominal is pre-treated */
				if(i0) dspmulcreal(P(P(i0, isa, ii0)), si, P(seotfk), wvlsig);
				if(gx||gy){
					ccp(&seotfk, seotfj);
					if(angles){//Apply derivative in rotated coordinate
						//derivative of i0 along radial/azimuthal direction
						const real ct=cos(angles[isa]);
						const real st=sin(angles[isa]);

						for(int iy=0; iy<notfy; iy++){
							for(int ix=0; ix<notfx; ix++){
								P(seotfk, ix, iy)*=ct*Ux[ix]+st*Uy[iy];
								P(seotfj, ix, iy)*=-st*Ux[ix]+ct*Uy[iy];
							}
						}
					} else{
						for(int iy=0; iy<notfy; iy++){
							for(int ix=0; ix<notfx; ix++){
								P(seotfk, ix, iy)*=Ux[ix];
								P(seotfj, ix, iy)*=Uy[iy];
							}
						}
					}
					if(gx){
						cfft2(seotfk, 1);
						dspmulcreal(P(P(gx, isa, ii0)), si, P(seotfk), wvlsig);
					}
					if(gy){
						cfft2(seotfj, 1);
						dspmulcreal(P(P(gy, isa, ii0)), si, P(seotfj), wvlsig);
					}
				}
			}/*for isa */
			cellfree(se_cache);
		}/*for ii0*/
	}/*iwvl */
	if(i0&&i0scale){//scale after all wavelengths are accumulated
		for(int ii0=0; ii0<ni0; ii0++){
			const real* area=P(PR(saa, ii0, 0));
			for(int isa=0; isa<nsa; isa++){
				real scale=area[isa]/dsum(P(i0, isa, ii0));
				dscale(P(i0, isa, ii0), scale);
				if(gx) dscale(P(gx, isa, ii0), scale);
				if(gy) dscale(P(gy, isa, ii0), scale);
			}
		}
	}
}
