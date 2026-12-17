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
#include "loc.h"
#include "petal.h"
#include "phase.h"
#include "phase_gpu.h"
#include "mkdtf.h"
/**
   Create petal piston mode to OPD interaction matrix and/or Convert petal modes to petal OPD.
   Petal tip/tilt is no longer included as common tip/tilt can be recreated with global tip/tilt
   and differential petal tip/tilt creates high order modes that can be sensed.

   @param[out] ph Output the interaction matrix from petal modes to OPD. Old content is freed. Can be NULL.
   @param[out] popd Output the opd from petal mode vector. Can be NULL.
   @param[in] loc The phase screen grid. Replacing nx, ny, cx, cy. Can be NULL.
   @param[in] nx Size of the phase screen grid along x.
   @param[in] ny Size of the phase screen grid along y.
   @param[in] cx Center of pupil along x in unit of grid points.
   @param[in] cy Center of pupil along y in unit of grid points.
   @param[in] npetal Number of petals.
   @param[in] theta Petal gap offset angle (in radian). 0 means petal gaps aligns against y axis.
   @param[in] mode The petal mode vector of length npetal. Required if popd is set.
*/
static void petal_do(dsp **ph, dmat **popd, const loc_t *loc, long nx, long ny, real cx, real cy, long npetal, real theta, const dmat *mode){
	if(!ph&&!popd){
		warning("Either ph or popd should be set. No action\n");
		return;
	}
	if(npetal<=1){
		error("npetal=%ld is invalid\n", npetal);
		return;
	}
	if(popd&&(!mode||PN(mode)!=npetal)){
		error("Mode must be set and have length of %ld in order to output OPD\n", npetal);
		return;
	}
	if (loc){
		nx=loc->nloc;
		ny=1;
	}
	long ncol=npetal;
	real dtheta=TWOPI/npetal;//central angle
	
	theta=M_PI*1.5-theta;
	while(theta<M_PI) theta+=TWOPI;
	dsp *ht=NULL;
	spint *pp=NULL, *pi=NULL;
	real *px=NULL;
	if(ph){
		ht=dspnew(ncol, nx*ny, nx*ny*ncol/(npetal-1));//transpose of the final result
		pp=ht->pp;
		pi=ht->pi;
		px=ht->px;
	}
	if(popd){
		dinit(popd, nx, ny);
	}
	//info("nx=%ld, ny=%ld, cx=%g, cy=%g\n", nx, ny, cx, cy);
	long count=0;
	long icol=0;
	for(long iy=0; iy<ny; iy++){
		for(long ix=0; ix<nx; ix++){
			real thetai;
			if(loc){
				thetai=atan2(loc->locy[ix], loc->locx[ix])+theta;//guaranteed to >0
			}else{
				thetai=atan2(iy-cy, ix-cx)+theta;
			}
			thetai=fmod(thetai, TWOPI);//between 0 and TWOPI
			real fseg=thetai/dtheta;
			long iseg=ifloor(fseg);
			if(iseg>=npetal) iseg-=npetal;//round off when thetai is close to TWOPI
			int onedge=0;
			if(fabs(iseg-fseg)<1e-4){
				onedge=-1;
			}else if(fabs(iseg+1-fseg)<1e-4){
				onedge=1;//skip points right at the petal gap
			}
			if(ph){
				pp[icol++]=count;
				px[count]=1; 		   		   
				pi[count]=iseg; 
				count++;
				if(onedge){
					px[count-1]=0.5;
					px[count]=0.5;
					pi[count]=(iseg+npetal+onedge)%npetal;
					count++;
				}
				if(count>ht->nzmax){
					error("hpetal matrix overflows. count=%ld, nzmax=%ld\n", count, (long)ht->nzmax);
				}
			}
			if(popd){
				P(*popd, ix, iy)=P(mode, iseg);
				if(onedge){
					P(*popd, ix, iy)=P(mode, iseg)*0.5;
					P(*popd, ix, iy)+=P(mode, (iseg+onedge+npetal)%npetal)*0.5;
				}
			}
		}
	}
	if(ph){
		pp[nx*ny]=count;
		dspsetnzmax(ht, count);
		if(*ph) dspfree(*ph);
		*ph=dsptrans(ht);
		dspfree(ht);
	}
}
/**
   Create petal piston mode to OPD interaction matrix.

   @param[in] loc The phase screen grid. The pupil is centered at the origin.
   @param[in] npetal Number of petals.
   @param[in] theta Petal gap offset angle (in radian). 0 means petal gaps aligns against y axis.
   @return Newly allocated interaction matrix from petal modes to OPD; the caller frees it.
*/
dsp *petal_mkh_loc(const loc_t *loc, long npetal, real theta){
	dsp *h=NULL;
	petal_do(&h, NULL, loc, 0, 0, 0, 0, npetal, theta, NULL);
	return h;
}
/**
   Create petal piston mode to OPD interaction matrix.

   @param[in] nx Size of the phase screen grid along x.
   @param[in] ny Size of the phase screen grid along y.
   @param[in] cx Center of pupil along x in unit of grid points.
   @param[in] cy Center of pupil along y in unit of grid points.
   @param[in] npetal Number of petals.
   @param[in] theta Petal gap offset angle (in radian). 0 means petal gaps aligns against y axis.
   @return Newly allocated interaction matrix from petal modes to OPD; the caller frees it.
*/
dsp *petal_mkh(long nx, long ny, real cx, real cy, long npetal, real theta){
	dsp *h=NULL;
	dbg("nx=%ld, ny=%ld, cx=%g, cy=%g\n", nx, ny, cx, cy);
	petal_do(&h, NULL, NULL, nx, ny, cx, cy, npetal, theta, NULL);
	return h;
}
/**
   Convert petal modes to petal OPD.

   @param[out] opd Output the opd from petal mode vector. Must be preallocated; its size defines the grid.
   @param[in] cx Center of pupil along x in unit of grid points.
   @param[in] cy Center of pupil along y in unit of grid points.
   @param[in] npetal Number of petals.
   @param[in] theta Petal gap offset angle (in radian). 0 means petal gaps aligns against y axis.
   @param[in] mode The petal mode vector of length npetal.
*/
void petal_opd(anydmat opd, real cx, real cy, long npetal, real theta, const dmat *mode){
	petal_do(NULL, &opd.dm, NULL, NX(opd.dm), NY(opd.dm), cx, cy, npetal, theta, mode);
}
/**
   Convert petal modes to petal OPD. Alternative interface

   @param[in] nx Size of the phase screen grid along x.
   @param[in] ny Size of the phase screen grid along y.
   @param[in] cx Center of pupil along x in unit of grid points.
   @param[in] cy Center of pupil along y in unit of grid points.
   @param[in] npetal Number of petals.
   @param[in] theta Petal gap offset angle (in radian). 0 means petal gaps aligns against y axis.
   @param[in] mode The petal mode vector of length npetal.
   @return Newly allocated opd from petal mode vector; the caller frees it.
*/
dmat *petal_mkopd(long nx, long ny, real cx, real cy, long npetal, real theta, const dmat *mode){
	dmat *opd=NULL;
	petal_do(NULL, &opd, NULL, nx, ny, cx, cy, npetal, theta, mode);
	return opd;
}
/**
 * Struct for petal mode reconstruction
*/
typedef struct petal_t{
	dmat *amp; /**<Pupil amplitude*/
	dsp *hpetal;/**<Petal modes*/
	dmat *mod; /**<Model matrix*/
	dmat *rmod;/**<Pseudo Inverse of mod*/
	lmat *ind; /**<Mapping from mod columns (from 2+) to petals*/
	real fembed;/**<Embedding factor for FFT. Use 2. */
	dmat *otf; /**<Pixel size and blur transfer function to deblur PSF.*/
	int nrep;  /**<Number of gerchberg_saxton iterations*/
	int npetal;/**<Number of petals*/
	int npsf;  /**<Number of pixels to use*/
	long nsa;  /**<Number of subapertures in this group.*/
	int withtt;/**<Whether mod include tip/tilt*/
	real cx;   /**<Pupil center along x in grid points of amp.*/
	real cy;   /**<Pupil center along y in grid points of amp.*/
	gpu_gs_t *gpu;/**<Phase retrieval of this subaperture in GPU (petal_set_gpu(), owned). NULL: in CPU.*/
}petal_t;
/**
   Free the petal_t array

   @param[in] p The array of max(1, p->nsa) petal_t to free. Can be NULL.
*/
void petal_free(petal_t *p){
	if(!p) return;
	long nsa=p->nsa;
	if(!nsa) nsa=1;
	for(long isa=0; isa<nsa; isa++){
		dfree(p[isa].amp);
		dspfree(p[isa].hpetal);
		dfree(p[isa].mod);
		dfree(p[isa].rmod);
		lfree(p[isa].ind);
		dfree(p[isa].otf);
		gpu_gs_free(p[isa].gpu);
	}
	free(p);
}
/**
   Free an array of np petal_t pointers, and the array itself.

   @param[in] p The array of petal_t pointers. Can be NULL.
   @param[in] np Number of elements in p.
*/
void petal_free_all(petal_t **p, int np){
	if(!p || !np) return;
	for(int ip=0; ip<np; ip++){
		petal_free(p[ip]);
	}
	free(p);
}
/**
   Connect petal measurements by TTF quadrants.

   @param[out] mout The petal measurements for the entire pupil (npetal*1).
   @param[in] mphi The petal measurements for each quadrant (npetal*nsa). NAN marks unmeasured petals.
   @param[in] npetal The number of petals.
   @param[in] nsa Number of subapertures.
*/
void petal_connect(dmat **mout, dmat *mphi, int npetal, long nsa){
	if(NX(mphi)!=npetal||NY(mphi)!=nsa){
		error("mphi has invalid size\n");
		return;
	}
	dinit(mout, npetal, 1);
	dmat *diff=*mout;
	dzero(diff);
	int inan=npetal;
	for(int ip=0; ip<npetal; ip++){
		long ct=0;
		int ip1=(ip+1)%npetal;
		for(int isa=0; isa<nsa; isa++){
			real dp=P(mphi, ip1, isa)-P(mphi, ip, isa);
			if(!isnan(dp)){
				P(diff, ip1)+=dp;
				ct++;
			}
		}
		if(ct>1){
			P(diff, ip1)/=ct;
		} else if(ct==0){
			P(diff, ip1)=NAN;
			if(inan==npetal) inan=ip;
		}
	}
	//dshow(diff, "diff1");
	if(inan==npetal){
		//no invalid gap. Start from petal 0 with value 0 and accumulate.
		const real d0=P(diff, 0);//difference from the last petal to petal 0
		P(diff, 0)=0;
		for(int ip=1; ip<npetal; ip++){
			P(diff, ip)+=P(diff, ip-1);
		}
		//The sum of differences around the ring should be zero. Distribute the closure error.
		const real reduce=-(P(diff, npetal-1)+d0)/npetal;
		for(int ip=1; ip<npetal; ip++){
			P(diff, ip)+=reduce*ip;
		}
	}else{
		for(int jp=0; jp<npetal; jp++){
			int ip=(jp+inan)%npetal;//start from behind first gap
			int ip1=(ip+1)%npetal;
			if(isnan(P(diff, ip1))){
				P(diff, ip1)=0;//reset accumulation
			} else{
				P(diff, ip1)+=P(diff, ip);
			}
		}
	}
	//dshow(diff, "diff2");
}

/**
   Phase retrieval setup of petal measurements from PSF for a subapertures of a WFS.

   @param[out] petal The petal reconstruction parameters. Must be preallocated.
   @param[in] amp The pupil plane amplitude map of this subaperture (square). Referenced, not copied.
   @param[in] cx Coordinate of the pupil center along x in unit of grid points.
   @param[in] cy Coordinate of the pupil center along y in unit of grid points.
   @param[in] npetal Number of petals.
   @param[in] pdtheta Ratio of pixtheta/dtheta.
   @param[in] pixblur Pixel blur ratio.
   @param[in] theta The pupil clocking angle (CCW) in radian.
   @param[in] npsf Number of PSF pixels to use.
   @param[in] nsa Number of subapertures within the given WFS.
   @param[in] withtt Whether tip/tilt in included in the reconstruction.
*/
static void petal_setup_sa(petal_t *petal, const dmat *amp, real cx, real cy, int npetal, real pdtheta, real pixblur, real theta, int npsf, long nsa, int withtt){
	const long nloc=PN(amp);
	const long nx=round(sqrt(nloc));
	const long ny=nloc/nx;
	if(!petal){
		error("petal should be pre-allocated\n");
		return;
	}
	dmat *mod=NULL;
	lmat *map=NULL;
	
	dsp* hp=petal_mkh(nx, ny, cx, cy, npetal, theta);
	if(nsa>1){
		map=dspdropemptycol(hp);
	}
	dspfull(&mod, hp, 'n', 1); 
	if(nsa==1){//modify the modes for tip/tilt with opposing petals
		for(int i=0; i<npetal/2; i++){
			for(long ix=0; ix<NX(mod); ix++){
				P(mod,ix,i)-=P(mod,ix,i+npetal/2);
			}
		}
		dresize(mod, NX(mod), npetal/2);
	}
	if(withtt){
		loc_t *tt=mksqloc(nx, ny, 2./nx, 2./ny, -1, -1);
		dmat *hmod=dcat(mod, tt->dmat, 2);
		locfree(tt);
		dfree(mod);
		mod=hmod;
	}
	
	dmat *wt=dref_reshape(amp, PN(amp),1);
	petal->amp=dref_reshape(amp, nx, ny);
	petal->hpetal=hp;
	petal->mod=mod;
	petal->rmod=dpinv(mod, wt);
	petal->ind=map;
	petal->fembed=2;
	petal->npsf=npsf;
	long notf=petal->npsf;//no need to use the FULL psf.
	if(pdtheta || pixblur) {
		dtf_otf(&petal->otf, notf, notf, pdtheta, pdtheta, 0, pixblur, 2);
		dbg("creating otf with %ld, %g, %g\n", notf, pdtheta, pixblur);
	}
	petal->npetal=npetal;
	petal->nsa=nsa;
	petal->withtt=withtt;
	petal->cx=cx;
	petal->cy=cy;
	dfree(wt);
	//info("setup_sa done\n");
}

/**
   Phase retrieval setup of petal measurements from PSFs for all subapertures of a WFS.

   @param[in] saloc Coordinate of the lower left point (where amp is defined) of each subaperture. NULL or empty for a single subaperture.
   @param[in] dx Grid spatial sampling (same unit as saloc).
   @param[in] amp The pupil plane amplitude map. Sorted by subapertures.
   @param[in] pdtheta Ratio of pixtheta/dtheta.
   @param[in] pixblur Pixel blur ratio.
   @param[in] npetal Number of petals. Must be even for a single subaperture (opposing petals are paired).
   @param[in] theta The pupil clocking angle (CCW) in radian.
   @param[in] npsf Number of PSF pixels to use.
   @param[in] withtt Whether tip/tilt in included in the reconstruction.
   @return Newly allocated array of nsa petal_t; free with petal_free().
*/
petal_t *petal_new(const loc_t *saloc, real dx, const dmat *amp, real pdtheta, real pixblur, int npetal, real theta, int npsf, int withtt){
	const long nsa=(saloc&&saloc->nloc>0)?saloc->nloc:1;
	const long nloc=PN(amp)/nsa;
	const long nx=round(sqrt(nloc));
	const long ny=nloc/nx;
	if(nsa==1&&npetal%2){
		error("npetal=%d must be even for a single subaperture.\n", npetal);
	}
	petal_t *petal=mycalloc(nsa, petal_t);
	for(int isa=0; isa<nsa; isa++){
		real ox=nsa>1?saloc->locx[isa]/dx:-(nx/2-0.5);
		real oy=nsa>1?saloc->locy[isa]/dx:-(ny/2-0.5);
		//info("isa %d: ox=%g, oy=%g, dx=%g, dy=%g\n", isa, ox, oy, saloc->dx, saloc->dy);
		dmat *ampi=nsa>1?dsub(amp, isa*nloc, nloc, 0, 1):dref(amp);
		petal_setup_sa(&petal[isa], ampi, -ox, -oy, npetal, pdtheta, pixblur, theta, npsf, nsa, withtt); 
		dfree(ampi);
		/*writebin(petal[isa].mod, "mode_%d", isa);
		writebin(petal[isa].rmod, "rmode_%d", isa);
		writebin(petal[isa].amp, "amp_%d", isa);*/
	}
	//info("petal_setup_wfs done\n");
	return petal;
}
/**
   The number of subapertures of a petal reconstruction.

   @param[in] petal The petal reconstruction parameters from petal_new().
   @return The number of subapertures (elements of petal).
*/
long petal_nsa(const petal_t *petal){
	return petal?MAX(petal->nsa, 1):0;
}
/**
   The inputs of the phase retrieval (gerchberg_saxton()) of a subaperture, to
   make its GPU handle with gpu_gs_new().

   @param[out] amp The pupil amplitude.
   @param[out] mode The modes.
   @param[out] rmod The modal reconstructor.
   @param[out] fembed The embedding factor for the FFT.
   @param[in] petal The petal reconstruction parameters from petal_new().
   @param[in] isa The subaperture.
*/
void petal_gs_input(const dmat **amp, const dmat **mode, const dmat **rmod, real *fembed, const petal_t *petal, long isa){
	if(!petal||isa<0||isa>=petal_nsa(petal)){
		error("isa=%ld is invalid.\n", isa);
		return;
	}
	*amp=petal[isa].amp;
	*mode=petal[isa].mod;
	*rmod=petal[isa].rmod;
	*fembed=petal[isa].fembed;
}
/**
   Set the GPU handle of the phase retrieval of a subaperture (from
   gpu_gs_new() with petal_gs_input()), which petal_solve() then uses. The
   petal reconstruction owns it and frees it with gpu_gs_free().

   @param[in,out] petal The petal reconstruction parameters from petal_new().
   @param[in] isa The subaperture.
   @param[in] gs The handle. NULL to use CPU.
*/
void petal_set_gpu(petal_t *petal, long isa, gpu_gs_t *gs){
	if(!petal||isa<0||isa>=petal_nsa(petal)){
		error("isa=%ld is invalid.\n", isa);
		return;
	}
	gpu_gs_free(petal[isa].gpu);
	petal[isa].gpu=gs;
}
/**
   Remove blurry caused by otf.

   @param[in,out] psf PSF with peak in center. Deblurred in place.
   @param[in] otf Detector otf with peak in corner. Frequencies where it is
   below 1e-6 of its maximum are not changed.
*/
void deblur(dmat *psf, const dmat *otf){
	cmat *wvf=cnew(NX(otf), NY(otf));
	cembedd(wvf, psf, 0);
	cfft2(wvf, -1);
	const real thres=dabsmax(otf)*1e-6;//skip (near) zeros of the otf (round off at zero crossings)
	for(long i=0; i<PN(wvf); i++){
		if(fabs(P(otf, i))>thres) P(wvf, i)/=P(otf, i);
	}
	cfft2(wvf, 1);
	if(NX(psf)==NX(otf)){
		creal_to(&psf, 0, wvf, 1./PN(wvf));//cancel FFT scaling effect.
	} else{
		dmat *tmp=NULL;
		creal_to(&tmp, 0, wvf, 1./PN(wvf));
		dembed(psf, tmp, 0);
		dfree(tmp);
	}
	cfree(wvf);
}
/**
   The focal plane amplitude for phase retrieval from a subaperture PSF: the
   central petal->npsf pixels, deblurred by the pixel transfer function,
   square root normalized to a peak of 1.

   @param[in] petal The petal reconstruction parameters of the subaperture.
   @param[in] ints The PSF, centered at pixel (n/2, n/2).
   @return The amplitude, or NULL if the PSF has no signal.
*/
static dmat *petal_amp2(const petal_t *petal, const dmat *ints){
	dmat *amp2=dnew(petal->npsf, petal->npsf);
	dembed(amp2, ints, 0);//pick only central region
	if(petal->otf){
		deblur(amp2, petal->otf);
	}
	const real amax=dmax(amp2);
	if(!(amax>0)){
		dfree(amp2);
		return NULL;
	}
	for(long i=0; i<PN(amp2); i++){
		P(amp2, i)=sqrt(MAX(0, P(amp2, i))/amax);
	}
	return amp2;
}
/**
   Phase retrieval of petal measurements from PSF for a subaperture

   @param[out] phi1 The reconstructed pupil phase in zonal space. Can be NULL.
   @param[out] mphi1 The reconstructed pupil phase (if phi1b is specified, the update from phi1b) in modal space. Can be NULL.
   @param[in] petal The petal reconstruction parameters.
   @param[in] ints The (subaperture) PSF, centered at pixel (n/2, n/2) like the
   output of an FFT after fftshift. A Shack-Hartmann WFS image centered
   between the central pixels must be shifted by half a pixel first.
   @param[in] phi1b The initial pupil phase estimate in zonal or modal (only nsa==1) space. Can be NULL.
   @param[in] nrep Number of gerchberg saxton iterations. 0 means 8.
*/
void petal_solve_sa(dmat **phi1, dmat **mphi1, const petal_t *petal, const dmat *ints, const dmat *phi1b, int nrep){
	if(!nrep) nrep=8;
	dmat *amp2=petal_amp2(petal, ints);
	/*The PSF is not recentered on its centroid: the petal steps within a
	  subaperture tilt its image, so the centroid is part of the signal.
	  Recentering removes it and biases the estimate toward zero. Tip/tilt
	  that is not caused by petals is fitted by the tip/tilt modes (withtt).*/
	if(!amp2){//no measurement: the petals are marked as not measured (nsa>1) or not updated (nsa==1).
		warning("amp2 is zero. cannot proceed\n"); 
		if(mphi1){
			dinit(mphi1, petal->npetal, 1);
			dset(*mphi1, petal->nsa>1?NAN:0);
		}
		if(phi1){
			dinit(phi1, NX(petal->amp), NY(petal->amp));
			dzero(*phi1);
			if(phi1b&&PN(phi1b)==PN(petal->amp)) memcpy(P(*phi1), P(phi1b), PN(phi1b)*sizeof(real));
		}
		return;
	}
	dmat *mphi1t=NULL;
	dmat *phi1b2=NULL;
	if(phi1b){
		if(PN(phi1b)==PN(petal->amp)){
			phi1b2=dref(phi1b);
		}else if(PN(phi1b)==petal->npetal){
			dspmm(&phi1b2, petal->hpetal, phi1b, "nn", 1);
		}else{
			error("Phi1b has invalid size\n");
			dfree(amp2);
			return;
		}
	}
	//dshow(phi1b, "phi1b");
	//dshow(phi1b2, "phi1b2");
	if(!petal->gpu||gpu_gs_solve(phi1, &mphi1t, petal->gpu, amp2, phi1b2, nrep)){
		gerchberg_saxton(phi1, &mphi1t, petal->amp, amp2, phi1b2, petal->mod, petal->rmod, petal->fembed, nrep);
	}
	if(mphi1){
		dinit(mphi1, petal->npetal, 1);
		if(petal->nsa>1){
			dset(*mphi1, NAN);
			for(int i=0; i<PN(petal->ind); i++){
				P(*mphi1, P(petal->ind, i))=P(mphi1t,i);
			}
		}else{
			for(int i=0; i<petal->npetal/2; i++){
				P(*mphi1, i)=P(mphi1t,i);
				P(*mphi1, i+petal->npetal/2)=-P(*mphi1, i);
			}
		}
	}
	dfree(mphi1t);
	dfree(amp2);
	dfree(phi1b2);
}
/**
   Phase retrieval reconstruction of petal measurements from PSFs for all subapertures of a WFS.

   @param[out] phi1 The reconstructed pupil phase in zonal space, sorted by subapertures. Can be NULL.
   @param[out] mphi1 The reconstructed pupil phase (if zonal phi1b is specified, the update from phi1b) in modal space for the entire pupil. Can be NULL.
   @param[in] petal The petal reconstruction parameters from petal_new().
   @param[in] ints The (subaperture) PSFs sorted by subapertures, each centered at pixel (n/2, n/2). See petal_solve_sa().
   @param[in] phi1b The initial pupil phase estimate in zonal or modal (only nsa==1) space. Can be NULL.
   @param[in] nrep Number of gerchberg saxton iterations. 0 means 8.
*/
void petal_solve(dcell **phi1, dmat **mphi1, const petal_t *petal, const dcell *ints, const dmat *phi1b, int nrep){
	if(!petal || !ints){
		warning("Unable to proceed: petal=%p, ints=%p\n", petal, ints);
		return;
	}
	const long nloc=PN(petal->amp);
	const long nsa=petal->nsa;
	if(phi1b && ((nsa>1 && PN(phi1b)!=nloc*nsa) || (nsa==1 && PN(phi1b)!=petal->npetal))){
		error("phi1b should have the same size as amp or is npetal for tt wfs.\n");
		return;
	}
	if(phi1) cellinit(phi1, nsa, 1);
	dmat *mval=dnew(petal->npetal, nsa);
	//if(mphi1) dinit(mphi1, petal->npetal, nsa>1?(nsa+1):1);
	//info("solve_sa wfs. amp is %ld, nsa is %ld, nloc is %ld.\n", PN(amp), nsa, nloc);
	for(long isa=0; isa<nsa; isa++){
		dmat *phi1bi=phi1b?(nsa>1?dsub(phi1b, isa*nloc, nloc, 0, 1):dref(phi1b)):NULL;
		dmat *mvali=nsa>1?drefcols(mval, isa, 1):dref(mval);
		petal_solve_sa(phi1?&P(*phi1,isa):NULL, &mvali, &petal[isa], P(ints, isa), phi1bi, nrep);
		dfree(phi1bi); 
		dfree(mvali);
	}
	if(mphi1){
		if(nsa>1){
			petal_connect(mphi1, mval, petal->npetal, nsa);
		}else{
			if(PN(phi1b)==petal->npetal){
				//don't add phi1b to mphi1. They may be the same memory.
				//For TT WFS, if modal phi1b is provided, add it to mphi1.
				dadd(&mval, 1, phi1b, 1);
			}
			dcp(mphi1, mval);
		}
	}
	dfree(mval);
}
/**
   Save the petal modes, amplitude and operators of each subaperture to files
   with names prefixed by format.

   @param[in] petal The petal reconstruction parameters. Can be NULL.
   @param[in] format The printf style file name prefix, followed by its arguments.
*/
void petal_save(petal_t *petal, const char *format, ...){
	format2fn;
	if(!petal) return;
	for(int isa=0; isa<petal->nsa; isa++){
		writebin(petal[isa].hpetal, "%s_hpetal_%d", fn, isa);
		writebin(petal[isa].mod, "%s_mode_%d", fn, isa);
		writebin(petal[isa].amp, "%s_amp_%d", fn, isa);
		writebin(petal[isa].rmod, "%s_rmod_%d", fn, isa);
	}
}
/**
   A convenient wrapper for petal_new and petal_solve to be called by Python.
   Phase retrieval setup and reconstruction of petal measurements from PSFs for all subapertures of a WFS.

   @param[out] phi1 The reconstructed pupil phase in zonal space, sorted by subapertures. Can be NULL.
   @param[out] mphi1 The reconstructed pupil phase (if phi1b is specified, the update from phi1b) in modal space for the entire pupil. Can be NULL.
   @param[in] ints The (subaperture) PSFs sorted by subapertures, each centered at pixel (n/2, n/2). See petal_solve_sa().
   @param[in] phi1b The initial pupil phase estimate. Can be NULL.
   @param[in] saloc Coordinate of the lower left point (where amp is defined) of each subaperture, in unit of amp grid spacing.
   @param[in] amp The pupil plane amplitude map. Sorted by subapertures.
   @param[in] pdtheta Ratio of pixtheta/dtheta.
   @param[in] pixblur Pixel blur ratio.
   @param[in] npetal Number of petals.
   @param[in] theta The pupil clocking angle (CCW) in radian.
   @param[in] nrep Number of gerchberg saxton iterations.
   @param[in] withtt Whether tip/tilt in included in the reconstruction.
*/
void petal_solve_wfs(dcell **phi1, dmat **mphi1, const dcell *ints, const dmat *phi1b, const loc_t *saloc, const dmat *amp, real pdtheta, real pixblur, int npetal, real theta, int nrep, int withtt){
	petal_t *petal=petal_new(saloc, 1, amp, pdtheta, pixblur, npetal, theta, 16, withtt);
	if(petal) petal_solve(phi1, mphi1, petal, ints, phi1b, nrep);
	if(petal) petal_free(petal);
}
/**
   Joint petal reconstruction of several WFS (see petal_joint_new()).
*/
struct petal_joint_t{
	long nsa;      /**<Total number of subapertures.*/
	long npetal;   /**<Number of petals.*/
	real out2m;    /**<Conversion of the petal coefficients to m.*/
	const petal_t **psa;/**<The petal_t of each subaperture (borrowed).*/
	dcell *amp;    /**<Pupil amplitude of each subaperture (referenced).*/
	dmat *mod;     /**<Stacked modes: petals, the modes of each WFS, a piston per subaperture.*/
	dmat *rmod;    /**<Joint modal reconstructor.*/
	gpu_gs_joint_t *gpu;/**<Phase retrieval in GPU (petal_joint_set_gpu(), owned). NULL: in CPU.*/
};
/**
   Set up the joint petal reconstruction of several WFS. The Gerchberg-Saxton
   iterations of all their subapertures run in lockstep
   (gerchberg_saxton_joint()), and each projects the pupil phases of all
   subapertures at once onto the petal pistons (common to all), the modes of
   each WFS (tip/tilt, and for a WFS with several subapertures optionally
   focus and astigmatism, each global across its subapertures), and a piston
   per subaperture, which absorbs the arbitrary phase offset of each. This
   replaces the reconstruction of each subaperture alone, the stitching of
   their results (petal_connect()), and the use of one WFS as the start of the
   other.

   A WFS with one subaperture does not measure the petal modes that are
   symmetric about its center (the twin image ambiguity: the PSF of phase
   phi(r) and of -phi(-r) is the same), so only the antisymmetric part of its
   phase, (phi(r)-phi(-r))/2, is fitted, as with the opposing petal modes of
   petal_new(). The symmetric part comes from the WFS with several
   subapertures. Its field is rebuilt from all the modes.

   @param[in] petal The petal_t arrays of each WFS from petal_new() (borrowed; must outlive the result).
   @param[in] wvl The wavelength of each WFS.
   @param[in] wt The relative weight of each WFS. Can be NULL (all 1).
   @param[in] nwfs Number of WFS.
   @param[in] nmod Modes of a WFS with several subapertures: 2: tip/tilt, 3: and focus, 5: and astigmatism. A WFS with one subaperture always has tip/tilt.
   @return The joint reconstruction; free with petal_joint_free().
*/
petal_joint_t *petal_joint_new(petal_t **petal, const real *wvl, const real *wt, int nwfs, int nmod){
	if(!petal||!wvl||nwfs<1||(nmod!=2&&nmod!=3&&nmod!=5)){
		error("Invalid input: nwfs=%d, nmod=%d\n", nwfs, nmod);
		return NULL;
	}
	const long npetal=petal[0]->npetal;
	long nsatot=0, ntot=0, nmodw=0;
	for(int iw=0; iw<nwfs; iw++){
		if(!petal[iw]||petal[iw]->npetal!=npetal){
			error("WFS %d: petal is not set or has a different number of petals.\n", iw);
			return NULL;
		}
		const long nsa=petal_nsa(petal[iw]);
		nsatot+=nsa;
		nmodw+=nsa>1?nmod:2;
		for(long isa=0; isa<nsa; isa++) ntot+=PN(petal[iw][isa].amp);
	}
	petal_joint_t *pj=mycalloc(1, petal_joint_t);
	pj->nsa=nsatot;
	pj->npetal=npetal;
	pj->out2m=wvl[0]/TWOPI;//the petal coefficients are in radian at wvl[0]
	pj->psa=mycalloc(nsatot, const petal_t *);
	pj->amp=dcellnew(nsatot, 1);
	pj->mod=dnew(ntot, npetal+nmodw+nsatot);
	dmat *wtv=dnew(ntot, 1);//weighting: pupil amplitude times the WFS weight
	lmat *flip=lnew(ntot, 1);//the point at -r of a WFS with one subaperture; -1 for the others
	long jsa=0, row=0, colw=npetal;
	for(int iw=0; iw<nwfs; iw++){
		const long nsa=petal_nsa(petal[iw]);
		const int nm=nsa>1?nmod:2;
		const real scale=wvl[0]/wvl[iw];//petal phase in this WFS per coefficient
		real r2max=0;//pupil radius in grid points, to normalize the modes
		for(long isa=0; isa<nsa; isa++){
			const petal_t *p=&petal[iw][isa];
			for(long iy=0; iy<NY(p->amp); iy++){
				for(long ix=0; ix<NX(p->amp); ix++){
					if(P(p->amp, ix, iy)>0){
						const real x=ix-p->cx, y=iy-p->cy;
						r2max=MAX(r2max, x*x+y*y);
					}
				}
			}
		}
		const real R=r2max>0?sqrt(r2max):1;
		for(long isa=0; isa<nsa; isa++, jsa++){
			const petal_t *p=&petal[iw][isa];
			const long nx=NX(p->amp), ny=NY(p->amp);
			pj->psa[jsa]=p;
			P(pj->amp, jsa)=dref(p->amp);
			dmat *hp=NULL;
			dspfull(&hp, p->hpetal, 'n', 1);
			for(long ic=0; ic<NY(hp); ic++){
				const long ip=p->ind?P(p->ind, ic):ic;
				for(long i=0; i<NX(hp); i++){
					P(pj->mod, row+i, ip)=P(hp, i, ic)*scale;
				}
			}
			dfree(hp);
			for(long iy=0; iy<ny; iy++){
				for(long ix=0; ix<nx; ix++){
					const long i=row+ix+iy*nx;
					const real x=(ix-p->cx)/R, y=(iy-p->cy)/R;
					P(pj->mod, i, colw)=x;
					P(pj->mod, i, colw+1)=y;
					if(nm>2) P(pj->mod, i, colw+2)=x*x+y*y;
					if(nm>3){
						P(pj->mod, i, colw+3)=x*x-y*y;
						P(pj->mod, i, colw+4)=2*x*y;
					}
					P(pj->mod, i, npetal+nmodw+jsa)=1;//piston of this subaperture
					P(wtv, i)=P(p->amp, ix, iy)*(wt?wt[iw]:1);
					P(flip, i)=nsa>1?-1:(row+(nx-1-ix)+(ny-1-iy)*nx);
				}
			}
			row+=nx*ny;
		}
		colw+=nm;
	}
	//the fit uses the antisymmetrized modes and data (A) for a WFS with one subaperture: rmod=pinv(A*mod)*A
	dmat *modf=ddup(pj->mod);
	for(long ic=0; ic<NY(modf); ic++){
		for(long i=0; i<ntot; i++){
			if(P(flip, i)>=0) P(modf, i, ic)=0.5*(P(pj->mod, i, ic)-P(pj->mod, P(flip, i), ic));
		}
	}
	dmat *rmodf=dpinv(modf, wtv);
	pj->rmod=ddup(rmodf);
	for(long i=0; i<ntot; i++){
		if(P(flip, i)<0) continue;
		for(long ir=0; ir<NX(rmodf); ir++){
			P(pj->rmod, ir, i)=0.5*(P(rmodf, ir, i)-P(rmodf, ir, P(flip, i)));
		}
	}
	dfree(rmodf);
	dfree(modf);
	lfree(flip);
	dfree(wtv);
	return pj;
}
/**
   Free the joint petal reconstruction.

   @param[in] pj From petal_joint_new(). Can be NULL.
*/
void petal_joint_free(petal_joint_t *pj){
	if(!pj) return;
	gpu_gs_joint_free(pj->gpu);
	free(pj->psa);
	dcellfree(pj->amp);
	dfree(pj->mod);
	dfree(pj->rmod);
	free(pj);
}
/**
   The input of the joint phase retrieval, to make its GPU handle with
   gpu_gs_joint_new().

   @param[out] amp The pupil amplitude of each subaperture.
   @param[out] mode The stacked modes.
   @param[out] rmod The joint modal reconstructor.
   @param[out] fembed The embedding factor for the FFT.
   @param[in] pj From petal_joint_new().
*/
void petal_joint_gs_input(const dcell **amp, const dmat **mode, const dmat **rmod, real *fembed, const petal_joint_t *pj){
	if(!pj){
		error("pj is not set\n");
		return;
	}
	*amp=pj->amp;
	*mode=pj->mod;
	*rmod=pj->rmod;
	*fembed=pj->psa[0]->fembed;
}
/**
   Assign a GPU handle of the joint phase retrieval (from gpu_gs_joint_new()
   with petal_joint_gs_input()), which petal_joint_solve() then uses. The
   handle is owned and freed by pj. A previous one is freed.

   @param[in,out] pj From petal_joint_new().
   @param[in] gs The handle. NULL to use the CPU.
*/
void petal_joint_set_gpu(petal_joint_t *pj, gpu_gs_joint_t *gs){
	if(!pj){
		error("pj is not set\n");
		return;
	}
	gpu_gs_joint_free(pj->gpu);
	pj->gpu=gs;
}
/**
   Joint petal reconstruction from the images of all subapertures.

   @param[out] mphi1 The petal piston estimate (npetal, m), mean removed. Not updated if a subaperture has no signal.
   @param[in] pj From petal_joint_new().
   @param[in] ints The PSF of every subaperture, the WFS in the order given to
   petal_joint_new(), each centered at pixel (n/2, n/2). See petal_solve_sa().
   @param[in] nrep Number of Gerchberg-Saxton iterations. 0 means 8.
*/
void petal_joint_solve(dmat **mphi1, const petal_joint_t *pj, const dcell *ints, int nrep){
	if(!mphi1||!pj||!ints||PN(ints)!=pj->nsa){
		error("Invalid input: ints has %ld cells, expect %ld\n", ints?PN(ints):0, pj?pj->nsa:0);
		return;
	}
	if(!nrep) nrep=8;
	dcell *amp2=dcellnew(pj->nsa, 1);
	for(long isa=0; isa<pj->nsa; isa++){
		if(!(P(amp2, isa)=petal_amp2(pj->psa[isa], P(ints, isa)))){
			warning("Subaperture %ld has no signal. The petal estimate is not updated.\n", isa);
			dcellfree(amp2);
			return;
		}
	}
	dmat *mv=NULL;
	if(!pj->gpu||gpu_gs_joint_solve(&mv, pj->gpu, amp2, nrep)){
		gerchberg_saxton_joint(&mv, pj->amp, amp2, pj->mod, pj->rmod, pj->psa[0]->fembed, nrep);
	}
	dinit(mphi1, pj->npetal, 1);
	for(long ip=0; ip<pj->npetal; ip++){
		P(*mphi1, ip)=P(mv, ip)*pj->out2m;
	}
	dadds(*mphi1, -dmean(*mphi1));
	dfree(mv);
	dcellfree(amp2);
}
