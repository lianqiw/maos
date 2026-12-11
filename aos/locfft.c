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
#include "locfft.h"
#define TIMING 0
#if TIMING == 1
#define TIM(A) real tk##A=myclockd()
#else
#define TIM(A)
#endif

/**
   For routines that embed OPDs defined on loc to square(rectangular) array and do fft on it.
*/
struct locfft_work_t{
	pthread_mutex_t lock;
	cmat *wvf;/**<The FFT grid of a wavelength, zero when not in use.*/
};


/**
   Initialize the locfft_t struct that embeds OPD on loc into square arrays for FFT.

   @param[in] loc The loc (referenced, not copied).
   @param[in] amp The amplitude (referenced, not copied).
   @param[in] wvl The wavelength (m).
   @param[in] fftsize The suggested size for FFT, nwvl values. Can be NULL.
   @param[in] oversize Factor of oversize. 2 for Nyquist sampling.
   @param[in] fieldstop Size of field stop (radian) if used. 0 to disable.
   @return Newly allocated struct; free with locfft_free().
*/
locfft_t* locfft_new(loc_t* loc, const dmat* amp, const dmat* wvl, const lmat* fftsize, const real oversize, real fieldstop){
	const int nwvl=(int)(NX(wvl)*NY(wvl));
	locfft_t* locfft=mycalloc(1, locfft_t);
	locfft->embed=lcellnew(nwvl, 1);
	locfft->nembed=lnew(nwvl, 1);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		if(iwvl==0||(fftsize&&P(fftsize, iwvl)>0&&P(fftsize, iwvl)!=P(locfft->nembed, 0))){
			P(locfft->nembed, iwvl)=fftsize?P(fftsize, iwvl):0;
			P(locfft->embed, iwvl)=loc_create_embed(&P(locfft->nembed, iwvl), loc, oversize, 1);
		} else{
			P(locfft->embed, iwvl)=lref(P(locfft->embed, 0));
			P(locfft->nembed, iwvl)=P(locfft->nembed, 0);
		}
	}
	locfft->embedy=lnew(2, nwvl);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		if(iwvl>0&&P(P(locfft->embed, iwvl))==P(P(locfft->embed, 0))){
			P(locfft->embedy, 0, iwvl)=P(locfft->embedy, 0, 0);
			P(locfft->embedy, 1, iwvl)=P(locfft->embedy, 1, 0);
			continue;
		}
		const long nembed=P(locfft->nembed, iwvl);
		const lmat *embed=P(locfft->embed, iwvl);
		long iymin=nembed, iymax=-1;
		for(long iloc=0; iloc<PN(embed); iloc++){
			const long iy=P(embed, iloc)/nembed;
			if(iy<iymin) iymin=iy;
			if(iy>iymax) iymax=iy;
		}
		P(locfft->embedy, 0, iwvl)=iymin;
		P(locfft->embedy, 1, iwvl)=iymax-iymin+1;
	}
	locfft->work=mycalloc(nwvl, locfft_work_t);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		pthread_mutex_init(&locfft->work[iwvl].lock, NULL);
	}
	locfft->wvl=dref_reshape(wvl, nwvl, 1);
	locfft->amp=amp;
	locfft->loc=loc;
	locfft->ampsum=dsum(amp);
	locfft->ampnorm=dsumsq(amp);
	if(fieldstop){
		locfft->fieldstop=fieldstop;
		locfft->fieldmask=dcellnew(nwvl, 1);
		for(int iwvl=0; iwvl<nwvl; iwvl++){
			long nembed=P(locfft->nembed, iwvl);
			P(locfft->fieldmask, iwvl)=dnew(nembed, nembed);
			real dtheta=P(wvl, iwvl)/(loc->dx*nembed);//sampling of psf
			real radius=fieldstop/(dtheta*2);
			dbg("field stop is %g, dtheta is %g, radius is %g, nembed=%ld.\n", fieldstop, dtheta, radius, nembed);
			dcircle(P(locfft->fieldmask, iwvl), nembed/2, nembed/2, 1, 1, radius, 1);//centered at the zero frequency after fftshift
			dfftshift(P(locfft->fieldmask, iwvl));
		}
	}
	return locfft;
}
/**
   Frees the struct

   @param[in] locfft The struct to free. Can be NULL.
*/
void locfft_free(locfft_t* locfft){
	if(!locfft) return;
	if(locfft->work){
		for(long iwvl=0; iwvl<NX(locfft->wvl); iwvl++){
			pthread_mutex_destroy(&locfft->work[iwvl].lock);
			cfree(locfft->work[iwvl].wvf);
		}
		free(locfft->work);
	}
	cellfree(locfft->embedy);
	cellfree(locfft->embed);
	cellfree(locfft->nembed);
	cellfree(locfft->fieldmask);
	cellfree(locfft->wvl);
	free(locfft);
}
/**
   Computes strehl from OPD without doing FFT. The strehl is simply

   \f$s=\sum(A*exp[\frac{2\pi i}{\lambda}*\textrm{OPD}]) \f$

   where A is the amplitude map.

   @param[in] iopdevl The OPD (m).
   @param[in] amp The amplitude map.
   @param[in] wvl The wavelength (m).
   @return Complex sum (not normalized).
*/
static comp strehlcomp(const dmat* iopdevl, const dmat* amp, const real wvl){
	real wvk=TWOPI/wvl;
	double sr=0, si=0;//accumulated in double: the many small terms lose precision in float
	for(int iloc=0; iloc<NX(iopdevl); iloc++){
		const real phase=wvk*P(iopdevl, iloc);
		sr+=P(amp, iloc)*cos(phase);
		si+=P(amp, iloc)*sin(phase);
	}
	return COMPLEX((real)sr, (real)si);
}
/**
   Data of the thread partitions of locfft_psf().
*/
typedef struct{
	comp *psf;        /**<The FFT grid.*/
	const long *embed;/**<Index in the FFT grid of each point.*/
	const real *amp;  /**<Amplitude of each point.*/
	const real *opd;  /**<OPD of each point (m).*/
	real wvk;         /**<2*pi/wavelength.*/
	long nx;          /**<Size of the FFT grid along x.*/
	long ny;          /**<Size of the FFT grid along y.*/
	real scale;       /**<Scaling of locfft_shift_do().*/
}locfft_embed_t;
/**
   The complex pupil function amp*exp(i*wvk*opd) of the points of a thread
   partition, at their place in the FFT grid (locfft_psf()).
   @param[in] info The thread partition of the points.
   @return NULL.
*/
static void *locfft_embed_do(thread_t *info){
	const locfft_embed_t *data=(const locfft_embed_t *)info->data;
	for(long iloc=info->start; iloc<info->end; iloc++){
		data->psf[data->embed[iloc]]=data->amp[iloc]*EXPI(data->wvk*data->opd[iloc]);
	}
	return NULL;
}
/**
   Zero the elements of a thread partition of the FFT grid.
   @param[in] info The thread partition of the elements.
   @return NULL.
*/
static void *locfft_zero_do(thread_t *info){
	const locfft_embed_t *data=(const locfft_embed_t *)info->data;
	memset(data->psf+info->start, 0, sizeof(comp)*(info->end-info->start));
	return NULL;
}
/**
   X(fftshift) of the FFT grid scaled by data->scale (the same products as
   cfftshift() followed by cscale()) for the columns of a thread partition of
   the first half.
   @param[in] info The thread partition of the columns.
   @return NULL.
*/
static void *locfft_shift_do(thread_t *info){
	const locfft_embed_t *data=(const locfft_embed_t *)info->data;
	const long nx=data->nx;
	const long nx2=nx/2;
	const long ny2=data->ny/2;
	const real scale=data->scale;
	for(long iy=info->start; iy<info->end; iy++){
		comp *p1=data->psf+iy*nx;
		comp *p2=data->psf+(iy+ny2)*nx;
		for(long ix=0; ix<nx2; ix++){
			const comp tmp=p1[ix];
			p1[ix]=p2[ix+nx2]*scale;
			p2[ix+nx2]=tmp*scale;
		}
		for(long ix=0; ix<nx2; ix++){
			const comp tmp=p1[ix+nx2];
			p1[ix+nx2]=p2[ix]*scale;
			p2[ix]=tmp*scale;
		}
	}
	return NULL;
}
/**
   Run a function on the thread partitions of [0, n), one per nper elements.

   @param[in] fun The function.
   @param[in] data Its data.
   @param[in] n Number of elements.
   @param[in] nper Number of elements per thread.
*/
static void locfft_threads(thread_wrapfun fun, locfft_embed_t *data, long n, long nper){
	const long nthread=MAX(1, MIN((long)NTHREAD, n/nper));
	thread_t *tdata=thread_prep(0, n, nthread, fun, data);
	CALL_THREAD(tdata, 1);
	free(tdata);
}
/**
   Computes PSF from OPD by FFT. The PSF is computed as

   \f$\textrm{PSF}=\mathcal{F}[A\times exp[\frac{2\pi i}{\lambda}*\textrm{OPD}]]\f$

   The peak value (center) in the computed PSF is normalized by the peak value
   in the differaction limited PSF. In other words, the peak value in the
   computed PSF is the Strehl. Keep this in mind when you compute enclosed
   energy.

   Extract center part of psfsize.

   The FFT along x is done only for the columns that have points and, for a
   cropped PSF, that along y only for the rows that are kept (cfft2sub()). A
   cropped PSF is computed in a work array of locfft, which is not
   reallocated; concurrent callers use temporary ones.

   @param[in,out] psf2sp The complex PSF for each wavelength. Allocated if NULL, otherwise overwritten.
   @param[in] locfft The locfft struct.
   @param[in] opd The OPD defined on locfft->loc (m).
   @param[in] psfsize Size of PSF to extract for each wavelength. NULL for full size. 1 for Strehl only.
   @param[in] sum2one If set, normalize PSF to sum to 1; otherwise peak is Strehl.
*/
void locfft_psf(ccell** psf2sp, const locfft_t* locfft, const dmat* opd, const lmat* psfsize, int sum2one){
	int nwvl=(int)NX(locfft->wvl);
	if(!*psf2sp){
		*psf2sp=ccellnew(nwvl, 1);
	}
	ccell* psf2s=*psf2sp;
	if(NX(opd)!=NX(locfft->amp)){
		error("The length of opd should be %ld, but is %ld\n", NX(locfft->amp), NX(opd));
		return;
	}
OMP_TASK_FOR(4)	
	for(long iwvl=0; iwvl<nwvl; iwvl++){
		real psfnorm;
		if(sum2one){/**PSF sum to 1*/
			psfnorm=1./(sqrt(locfft->ampnorm)*P(locfft->nembed, iwvl));
		} else{/**PSF max is strehl*/
			psfnorm=1./locfft->ampsum;
		}
		if(!(fabs(psfnorm-1)>1.e-15)){
			psfnorm=1;//not scaled
		}
		if(psfsize&&P(psfsize, iwvl)==1){
			if(!P(psf2s, iwvl)){
				P(psf2s, iwvl)=cnew(1, 1);
			}
			P(P(psf2s, iwvl), 0)=strehlcomp(opd, locfft->amp, P(locfft->wvl, iwvl));
			if(psfnorm!=1) cscale(P(psf2s, iwvl), psfnorm);
		} else{
			TIM(0);
			const long nembed=P(locfft->nembed, iwvl);
			const long ncrop=(psfsize&&P(psfsize, iwvl)>0)?P(psfsize, iwvl):nembed;
			const int ref=ncrop==nembed;
			long iy0=0, ny1=nembed;//columns that have points
			if(locfft->embedy){
				iy0=P(locfft->embedy, 0, iwvl);
				ny1=P(locfft->embedy, 1, iwvl);
			}
			locfft_work_t *work=NULL;
			cmat* psf2=0;
			int zero=0;
			if(ref){//Full PSF is returned
				cmat **pout=&P(psf2s, iwvl);
				if(*pout&&(NX(*pout)!=nembed||NY(*pout)!=nembed)){
					cfree(*pout);
				}
				if(!*pout){
					*pout=cnew(nembed, nembed);
				}else{
					zero=1;//only the embed points are written below
				}
				psf2=*pout;
			} else{//Crop of PSF is returned. The work array is zero when not in use.
				work=locfft->work?&locfft->work[iwvl]:NULL;
				if(work&&pthread_mutex_trylock(&work->lock)){
					work=NULL;//in use by another thread
				}
				if(work){
					if(!work->wvf) work->wvf=cnew(nembed, nembed);
					psf2=work->wvf;
				}else{
					psf2=cnew(nembed, nembed);
				}
			}
			locfft_embed_t edata={P(psf2), P(P(locfft->embed, iwvl)), P(locfft->amp), P(opd), 
				(real)(TWOPI/P(locfft->wvl, iwvl)), nembed, nembed, psfnorm};
			if(zero){
				locfft_threads(locfft_zero_do, &edata, PN(psf2), 65536);
			}
			//The points in threads (exp is costly), one per 32768 points.
			locfft_threads(locfft_embed_do, &edata, NX(opd), 32768);
			TIM(1);
			const int full=cfft2sub(psf2, iy0, ny1, ref?0:ncrop, -1);
			TIM(2);
			if(ref){/*just reference */
				assert((nembed&1)==0);
				locfft_threads(locfft_shift_do, &edata, nembed/2, 65536/nembed+1);//cfftshift() and cscale()
			} else{/*create a new array, smaller. */
				if(!P(psf2s, iwvl)){
					P(psf2s, iwvl)=cnew(ncrop, ncrop);
				}
				ccpcorner2center(P(psf2s, iwvl), psf2);
				if(psfnorm!=1) cscale(P(psf2s, iwvl), psfnorm);
				if(work){//zero the elements that are written
					if(full){
						locfft_threads(locfft_zero_do, &edata, PN(psf2), 65536);
					}else{
						locfft_embed_t zdata=edata;
						zdata.psf=P(psf2)+iy0*nembed;
						locfft_threads(locfft_zero_do, &zdata, ny1*nembed, 65536);
						const long nc2=MIN(ncrop/2, nembed/2);
						for(long iy=0; iy<nembed; iy++){
							if(iy==iy0){
								iy=iy0+ny1-1;
							}else{
								memset(&P(psf2, 0, iy), 0, sizeof(comp)*nc2);
								memset(&P(psf2, nembed-nc2, iy), 0, sizeof(comp)*nc2);
							}
						}
					}
					pthread_mutex_unlock(&work->lock);
				}else{
					cfree(psf2);
				}
			}
			TIM(3);
#if TIMING
			info2("locfft_psf(%ld:%ldx%ld): exp %.4f, fft %.4f, shift %.4f.\n", iwvl, nembed, nembed,
				tk1-tk0, tk2-tk1, tk3-tk2);
#endif		
		}
	}
}
/**
   Apply a field stop to the OPD.

   @param[in] locfft The locfft struct with fieldmask set.
   @param[in,out] opd The OPD (m), replaced by the field stop filtered OPD.
   @param[in] wvlwts Weights of each wavelength.
*/
void locfft_fieldstop(const locfft_t* locfft, dmat* opd, const dmat* wvlwts){
	int nwvl=(int)NX(locfft->wvl);
	if(nwvl>1){
		warning("Not tested for multi-wavelength case yet.\n");
	}
	ccell* wvfs=ccellnew(nwvl, 1);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		long nembed=P(locfft->nembed, iwvl);
		lmat* embed=P(locfft->embed, iwvl);
		cmat* wvf=cnew(nembed, nembed);
		P(wvfs, iwvl)=wvf;
		//cfft2plan(wvf, -1); //cfft2plan(wvf, 1);
		real wvl=P(locfft->wvl, iwvl);
		real wvk=TWOPI/wvl;
		const real* amp=P(locfft->amp);
		for(int iloc=0; iloc<NX(opd); iloc++){
			P(wvf, P(embed, iloc))=amp[iloc]*EXPI(wvk*P(opd, iloc));
		}
		if(locfft->embedy){//along x only for the columns that have points
			cfft2sub(wvf, P(locfft->embedy, 0, iwvl), P(locfft->embedy, 1, iwvl), 0, -1);
		}else{
			cfft2(wvf, -1);
		}
		ccwmd(wvf, P(locfft->fieldmask, iwvl));
		cfft2(wvf, 1);
	}
	if(nwvl>1){
	/*Please fix this case. Need to do phase unwrapping first and average OPD
	 * for different wavelength result*/
		error("Not implemented yet\n");
	}
	dmat* opdold=ddup(opd); dzero(opd);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		real wvl=P(locfft->wvl, iwvl);
		real wvlh=wvl*0.5;
		real kki=wvl/(2*M_PI);
		cmat* wvf=P(wvfs, iwvl);
		lmat* embed=P(locfft->embed, iwvl);
		for(int iloc=0; iloc<NX(opd); iloc++){
			real val=carg(P(wvf, P(embed, iloc)))*kki;
			if(fabs(val-P(opdold, iloc))>wvlh){//need phase unwrapping
				warning_once("phase unwrapping is needed\n");
				real diff=fmod(val-P(opdold, iloc)+wvlh, wvl);
				if(diff<0) diff+=wvl;
				val=(diff-wvlh)+P(opdold, iloc);
			}
			P(opd, iloc)+=P(wvlwts, iwvl)*val;
		}
	}
	dfree(opdold);
	ccellfree(wvfs);
}
/**
   Apply the phase function out=in*exp(I*pi*(x^2+y^2)/(z*wvl)).

   @param[out] out The output complex field. Already allocated.
   @param[in] in The input complex field. If NULL, out is set to the phase function only. Can be the same as out.
   @param[in] dx Spatial sampling (m).
   @param[in] wvl Wavelength (m).
   @param[in] z Propagation distance (m).
*/
static void apply_h(cmat* out, const cmat* in, real dx, real wvl, real z){
	real coeff=(M_PI/(z*wvl))*dx*dx;
	long nx2=NX(out)/2;
	long ny2=NY(out)/2;
	if(in){
		for(long iy=0; iy<NY(out); iy++){
			real ysq=(iy-ny2)*(iy-ny2);
			for(long ix=0; ix<NX(out); ix++){
				real ph=coeff*((ix-nx2)*(ix-nx2)+ysq);
				P(out, ix, iy)=P(in, ix, iy)*EXPI(ph);
			}
		}
	} else{
		for(long iy=0; iy<NY(out); iy++){
			real ysq=(iy-ny2)*(iy-ny2);
			for(long ix=0; ix<NX(out); ix++){
				real ph=coeff*((ix-nx2)*(ix-nx2)+ysq);
				P(out, ix, iy)=EXPI(ph);
			}
		}
	}
}
/**
   Fresnel propagation using either FFT or angular spectrum method.

   For FFT method, the output sampling is z*wvl/(dxin*nxin). For angular
   spectrum method, the output sampling equals to the input sampling. When the
   output sampling equals, the two methods agree. The angular spectrum method is
   unitary (propagating by -z reverses it) and its output is periodic.

   The output is normalized so that its squared sum equals to
   nx*ny*sum(abs(in)^2). Input argument scale should be supplied to cancel this
   scaling. 

   For the FFT method, a short propagation distance (that does not meet the
   sampling requirement) is done in two steps.

   The brutal force method (method=0) has the exact solution without using
   fresnel approximation. It is however very slow. The results agrees with
   method=1 or 2 when the sampling agrees and the approximation holds.

   @param[in,out] pout Output complex field. Sampling depends on method. Allocated if NULL (32x32 for method 0, same size as in otherwise).
   @param[in,out] pdxout Sampling of output. For method=0 it can be supplied, otherwise z*wvl/(dxin*nx) is used. Set on output.
   @param[in] in Input complex field, Amp*exp(-i*k*opd).
   @param[in] dxin Spatial sampling of in (m).
   @param[in] wvl Wavelength (m).
   @param[in] z Propagation distance (m).
   @param[in] scale Scaling to be applied to out to preserve energy. 0: determine from input.
   @param[in] method Propagation method, 0: brutal force, 1: FFT, 2: angular spectrum, -1: auto between 1 and 2.
*/
static void fresnel_prop_do(cmat** pout, real* pdxout, const cmat* in, real dxin, real wvl, real z, real scale, int method, int split);
void fresnel_prop(cmat** pout, real* pdxout, const cmat* in, real dxin, real wvl, real z, real scale, int method){
	fresnel_prop_do(pout, pdxout, in, dxin, wvl, z, scale, method, 1);
}
/**
   Implements fresnel_prop(). The FFT method (method=1) with a short
   propagation distance is done in two steps (z+zmin and -zmin) if split is set.
*/
static void fresnel_prop_do(cmat** pout, real* pdxout, const cmat* in, real dxin, real wvl, real z, real scale, int method, int split){
	if(method){
		if(!*pout){
			*pout=cnew(NX(in), NY(in));
		} else{
			if(NX(*pout)!=NX(in)){
				error("Output array should have the same dimension as input array.\n");
				return;
			}
		}
		if(method==-1){
			//when dp is smaller than dx, use angular spectrum method.
			real dp=fabs(z)*wvl/(dxin*NX(in));
			if(dp<dxin){
				method=2;
			}else{
				method=1;
			}
		}
		real ratio=pow(fabs(z), 3)*8*wvl/pow(dxin*NX(in), 4);
		if(method==1&&split&&ratio<1e6&&z!=0){//only the FFT method needs it. The angular spectrum method is exact.
			real zmin=pow(1e6/ratio,1./3)*z*1.1;
			warning_once("ratio is only %g, will use a two step propagation for %g and %g.\n", ratio, z+zmin, -zmin);
			real dxout1=0;
			fresnel_prop_do(pout, &dxout1, in, dxin, wvl, z+zmin, scale, method, 0);
			//the second step does not scale the energy further (unless normalized by scale=0).
			fresnel_prop_do(pout, pdxout, *pout, dxout1, wvl, -zmin, scale>0?1./sqrt(PN(in)):0, method, 0);
			return;
		}
	}
	if(scale<=0){
		scale=1./sqrt(csumsq(in)*PN(in));
	}
	cmat* out=*pout;
	if(method==0){//brutal force method
		//Do not multiply dx*dy to the integrand or apply 1/(wvl*z) to the output 
		//Due to normalization in discrete domain.
		//Confirmed to agree with method=1 or 2 when sampling agrees.
		real wvk=TWOPI/wvl;
		real zz=z*z;
		real dxout=*pdxout;
		if(!dxout){
			*pdxout=dxout=z*wvl/(dxin*NX(in));
		}
		if(!out){
			out=*pout=cnew(32,32);
		}
		OMP_TASK_FOR(4)
		for(long iyo=0; iyo<NY(out); iyo++){
			const real y=(iyo-NY(out)/2)*dxout;
			for(long ixo=0; ixo<NX(out); ixo++){
				const real x=(ixo-NX(out)/2)*dxout;
				comp res=0;
				for(long iyi=0; iyi<NY(in); iyi++){
					real yp=(iyi-NY(in)/2)*dxin;
					for(long ixi=0; ixi<NX(in); ixi++){
						real xp=(ixi-NX(in)/2)*dxin;
						const real d2=pow(x-xp, 2)+pow(y-yp, 2);
						const real r2=d2+zz;
						//wvk*(sqrt(r2)-|z|) without cancellation. The constant phase wvk*|z| is dropped as in the FFT method.
						const real ph=wvk*d2/(sqrt(r2)+fabs(z));
						res+=P(in, ixi, iyi)*EXPI(ph)*(zz/r2);
					}
				}
				P(out, ixo, iyo)=res*scale;
			}
		}
	} else if(method==1){//FFT method.
		apply_h(out, in, dxin, wvl, z);
		cfftshift(out);//FFT zero frequency is at corner.
		cfft2(out, -1);
		cfftshift(out);
		*pdxout=fabs(z)*wvl/(dxin*NX(in));
		apply_h(out, out, *pdxout, wvl, z);
		cscale(out, scale);
	} else if(method==2){//angular spectrum: apply the transfer function in the frequency domain.
		//The impulse response sampled in the spatial domain is aliased when dp<dxin, where this method is used.
		if(out!=in) ccp(&out, in);
		cfft2(out, -1);
		const long nx=NX(out), ny=NY(out);
		const real coeff=-M_PI*wvl*z/(dxin*dxin);//H=exp(-i*pi*wvl*z*(fx^2+fy^2))
		for(long iy=0; iy<ny; iy++){
			const real fy=(real)(iy<(ny+1)/2?iy:iy-ny)/ny;
			for(long ix=0; ix<nx; ix++){
				const real fx=(real)(ix<(nx+1)/2?ix:ix-nx)/nx;
				P(out, ix, iy)*=EXPI(coeff*(fx*fx+fy*fy));
			}
		}
		cfft2(out, 1);
		cscale(out, scale/sqrt((real)PN(out)));//same normalization as the FFT method
		*pdxout=dxin;
	} else{
		error("Invalid method\n");
	}
}
