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
#include "genotf.h"
#include "turbulence.h"
/**
private data struct to mark valid pairs of points.  */
typedef struct T_VALID{
	long n;
	long(*loc)[2];
}T_VALID;
/**
 Wrap the data to genotf to have multi-thread capability.*/
typedef struct GENOTF_T{
	ccell* otf;
	const loc_t* loc;     /**<the common aperture grid*/
	const dmat* amp;    /**<The amplitude map of all the (sub)apertures*/
	const dmat* opdbias;/**<The static OPD bias. */
	const dmat* area;   /**<area of a (sub)aperture*/
	real thres;/**<threshold to consider an (sub)aperture as full*/
	real wvl;  /**<The wavelength. only needef if opdbias is not null*/
	long npsfx;   /**<Size of PSF/OTF*/
	long npsfy;   /**<Size of PSF/OTF*/
	long nsa;    /**<Number of (sub)apertures*/
	long pttr;   /**<Remove piston/tip/tilt*/
	const dmat* B;
	const T_VALID* pval;
	long isafull;
	const cmat* otffull;
}GENOTF_T;

/**
   Generate OTF from the B or tip/tilted removed B matrix. Notice that tip/tilt
   in opdbias is NOT removed.

   @param[in,out] otf OTF of npsfx*npsfy with peak at the center. Allocated if NULL; otherwise overwritten.
   @param[in] pttr Whether to remove piston/tip/tilt from the covariance.
   @param[in] npsfx Size of the OTF along x.
   @param[in] npsfy Size of the OTF along y.
   @param[in] loc The aperture grid.
   @param[in] amp Amplitude on loc. NULL for uniform amplitude.
   @param[in] opdbias Static OPD bias on loc (m). NULL for none.
   @param[in] wvl Wavelength (m).
   @param[in] B Covariance of the OPD on loc (m^2).
   @param[in] pval Pairs of overlapping points for each OTF separation, from gen_pval().
*/
static void genotf_do(cmat** otf, long pttr, long npsfx, long npsfy,
	const loc_t* loc, const real* amp, const real* opdbias, real wvl,
	const dmat* B, const T_VALID* pval){
		/*real ampmean=dvecsum(amp, loc->nloc)/loc->nloc;
		if(ampmean<0.1){
			dbg("genotf_do: amplitude is too sparse: ampmean=%g\n", ampmean);
		}*/
		long nloc=loc->nloc;
		dmat *BP=ddup(B);/*duplicate since we need to modify it. */
		if(pttr){/*remove p/t/t from both sides of the B matrix */
			loc_remove_ptt(BP, loc, amp, NULL, 1);
		}

		if(!*otf){
			*otf=cnew(npsfx, npsfy);
		}
		/*Do the exponential: exp(-k2*D/2) with the structure function
		  D=B_ii+B_jj-2B_ij. Normalizing inside the exponential avoids overflow
		  of exp(k2*B) in single precision for large phase variance.*/
		real k2=pow(2*M_PI/wvl, 2);
		dmat* BPD=dnew(nloc, 1);
		for(long iloc=0; iloc<nloc; iloc++){
			P(BPD, iloc)=P(BP, iloc, iloc);
		}
		for(long iloc=0; iloc<nloc; iloc++){
			for(long jloc=0; jloc<nloc; jloc++){
				P(BP, jloc, iloc)=exp(k2*(P(BP, jloc, iloc)-0.5*(P(BPD, iloc)+P(BPD, jloc))));
			}
		}
		real otfnorm=0;
		if(amp){
			for(long iloc=0; iloc<nloc; iloc++){
				otfnorm+=amp[iloc]*amp[iloc];
			}
		} else{
			otfnorm=nloc;
		}
		otfnorm=1./otfnorm;
		
		real wvk=TWOPI/wvl;
		for(long jm=0; jm<npsfy; jm++){
			for(long im=0; im<npsfx; im++){
				long(*jloc)[2]=pval[im+jm*npsfx].loc;
				comp tmpc=0.;
				real tmpr=0.;
				for(long iloc=0; iloc<pval[im+jm*npsfx].n; iloc++){
					long iloc1=jloc[iloc][0];/*iloc1 is continuous. */
					long iloc2=jloc[iloc][1];/*iloc2 is not continuous. */
					real tmp12=P(BP, iloc2, iloc1);
					if(amp){
						tmp12*=amp[iloc1]*amp[iloc2];
					}
					if(opdbias){
						comp tmp3=EXPI(wvk*(opdbias[iloc1]-opdbias[iloc2]));
						tmpc+=tmp12*tmp3;
					} else{
						tmpr+=tmp12;
					}
				}
				P(*otf, im, jm)=(tmpc+tmpr)*otfnorm;
			}
		}
		dfree(BPD);
		dfree(BP);
}
/**
   A wrapper to execute genotf_do() in parallel for subapertures in pthreads

   @param[in] info Thread data with data pointing to GENOTF_T and the subaperture range in start, end.
   @return NULL.
*/
static void *genotf_wrap(thread_t* info){
	GENOTF_T* data=(GENOTF_T*)info->data;
	const long nsa=data->nsa;
	ccell* otf=data->otf;
	const loc_t* loc=data->loc;
	const long nxsa=loc->nloc;
	const real wvl=data->wvl;
	const dmat* area=data->area;
	const real thres=data->thres;
	const cmat* otffull=data->otffull;
	const dmat* amp=data->amp;
	const dmat* opdbias=data->opdbias;
	const long pttr=data->pttr;
	const dmat* B=data->B;
	const T_VALID* pval=data->pval;
	if(!(check(!area||NX(area)*NY(area)==nsa) 
		&& check(!amp||NX(amp)*NY(amp)==nxsa*nsa) 
		&& check(!opdbias||NX(opdbias)*NY(opdbias)==nxsa*nsa))){
		error("Invalid input\n");
		return NULL;
	}
	for(long isa=info->start; isa<info->end; isa++){
		info_progress(isa,nsa);
		const real* opdbiasi=NULL;
		if(opdbias){
			opdbiasi=P(opdbias)+isa*nxsa;
		} else{
			opdbiasi=NULL;
		}
		if(otffull&&(!area||P(area,isa)>thres)){
			ccp(&P(otf,isa), otffull);/*just copy the full array */
		} else if(!area||P(area,isa)>0.01){
			genotf_do(&P(otf,isa), pttr, data->npsfx, data->npsfy, loc, amp?P(amp)+isa*nxsa:NULL, opdbiasi, wvl, B, pval);
		} else if(P(otf,isa)){//skipped subaperture: remove stale value of reused output
			czero(P(otf,isa));
		}
	}
	//if(!detached && nsa>10) info2("Thread %ld done\n", info->ithread);
	return NULL;
}
/**
   Generate pairs of overlapping points for structure function.

   2010-11-08: removed amp. It caused wrong otf because it uses the amp of the
   first subaperture to build pval, but this one is not fully illuminated.

   @param[in] npsfx Size of the OTF along x.
   @param[in] npsfy Size of the OTF along y.
   @param[in] loc The aperture grid. Its map is created if not yet.
   @return Newly allocated array of npsfx*npsfy T_VALID. The caller frees pval[0].loc and then the array.
*/
static T_VALID* gen_pval(long npsfx, long npsfy, const loc_t* loc){
	const long nloc=loc->nloc;
	const real* locx=loc->locx;
	const real* locy=loc->locy;
	const long pvaltot=npsfx*npsfy*nloc*2;
	typedef long long2[2];
	long2* pval0=mymalloc(pvaltot, long2);
	if(!pval0){
		error("malloc for %ld failed\n", pvaltot);
	}
	T_VALID* pval=mymalloc(npsfx*npsfy, T_VALID);
	long count=0, count2;
	loc_create_map(loc);
	map_t* map=loc->map;
	long npsfx2=npsfx/2;
	long npsfy2=npsfy/2;
	real dx1=1./loc->dx;
	real dy1=1./loc->dy;
	lmat* mloc=lnew(2, loc->nloc);
	for(long iloc=0; iloc<loc->nloc; iloc++){
		P(mloc, 0, iloc)=(long)round((locx[iloc]-map->ox)*dx1);
		P(mloc, 1, iloc)=(long)round((locy[iloc]-map->oy)*dy1);
	}
	for(long jm=0; jm<npsfy; jm++){
		long jm2=(jm-npsfy2);/*peak in the center */
		for(long im=0; im<npsfx; im++){
			long im2=(im-npsfx2);
			count2=count;
			for(long iloc=0; iloc<loc->nloc; iloc++){
				long iloc2=(long)loc_map_get(map, P(mloc, 0, iloc)+im2, P(mloc, 1, iloc)+jm2);
				if(iloc2>0){
					pval0[count][0]=iloc;
					pval0[count][1]=iloc2-1;
					count++;
				}
			}
			pval[im+jm*npsfx].loc=pval0+count2;
			pval[im+jm*npsfx].n=count-count2;
		}
	}
	lfree(mloc);
	if(count>pvaltot){
		error("count=%ld > pvaltot=%ld\n", count, pvaltot);
	}
	/*loc_free_map(loc);*//*do not free map. dangerous in multi-threaded envorionment. where other threads may be visiting loc->map.*/
	/*pval0=myrealloc(pval0,count*2,int); //do not realloc. will change position. */
	return pval;
}
/**
   Compute the separation (distance) between each pair of points in loc.

   @param[in] loc Point coordinates.
   @return Newly allocated nloc*nloc matrix of separation (m). The caller frees it.
*/
static dmat* loc_sep(const loc_t* loc){
	long nloc=loc->nloc;
	real* locx=loc->locx;
	real* locy=loc->locy;
	dmat* sep=dnew(nloc, nloc);
	for(long i=0; i<nloc; i++){
		for(long j=i; j<nloc; j++){
			P(sep, i, j)=P(sep, j, i)=sqrt(pow(locx[i]-locx[j], 2)+pow(locy[i]-locy[j], 2));
		}
	}
	return sep;
}
/**
   Generate OTFs for an aperture or multiple subapertures. ALl these apertures
   must share the same geometry, but may come with different amplitude map and/or
   OPD biasas. if pttr is 1, the OTF will have tip/tilt removed. make r0 to
   infinity to build diffraction limited OTF. make r0 to infinity and opdbias to
   none null to build OTF for a static map.

   2020-01-21: Compute OTF using nyquist sampling and then upsample with FFT.

   @param[in,out] potf The otf array for output. Allocated if NULL; otherwise each OTF is overwritten (zeroed for (sub)apertures with area below 0.01).
   @param[in] loc the aperture grid (same for all apertures)
   @param[in] amp The amplitude map of all the (sub)apertures. NULL for uniform amplitude.
   @param[in] opdbias The static OPD bias (complex part of amp). NULL for none.
   @param[in] area normalized area of the (sub)apertures
   @param[in] thres The threshold to consider a (sub)aperture as full
   @param[in] wvl The wavelength (m).
   @param[in] cov The covariance. If not supplied use r0 and l0 for von Karman spectrum.
   @param[in] r0 Fried parameter (m).
   @param[in] l0 Outer scale (m).
   @param[in] npsfx Size of PSF along x.
   @param[in] npsfy Size of PSF along y.
   @param[in] nsa Number of (sub)apertures
   @param[in] pttr Remove piston/tip/tilt
*/
void genotf(ccell** potf, const loc_t* loc, const dmat* amp, const dmat* opdbias, const dmat* area, real thres, real wvl,
	const dmat* cov, real r0, real l0, long npsfx, long npsfy, long nsa, long pttr){
	if(amp&&loc->nloc*nsa!=NX(amp)*NY(amp)){
		error("loc and amp mismatch. loc->nloc=%ld, amp is %ldx%ld, nsa=%ld\n", loc->nloc, NX(amp), NY(amp), nsa);
		return;
	} else if(cov&&(loc->nloc!=NX(cov)||NX(cov)!=NY(cov))){
		error("loc and cov mismatch\n");
		return;
	} else if(nsa<1||npsfx<1||npsfy<1){
		error("nsa, notfx, notfy has to be at least 1\n");
		return;
	} else if(area&&NX(area)*NY(area)!=nsa){
		error("area has wrong size %ldx%ld, nsa=%ld\n", NX(area), NY(area), nsa);
		return;
	} else if(opdbias&&NX(opdbias)*NY(opdbias)!=loc->nloc*nsa){
		error("opdbias has wrong size %ldx%ld, expect %ld\n", NX(opdbias), NY(opdbias), loc->nloc*nsa);
		return;
	}
	/*creating pairs of points that both exist with given separation*/
	T_VALID* pval=gen_pval(npsfx, npsfy, loc);/*returns T_VALID array. */
	/* Generate the B matrix. */
	dmat* B=NULL;
	if(!cov){
		dmat* sep=loc_sep(loc);
		B=turbcov(sep, 0, r0, l0);
		dfree(sep);
		cov=B;
	}
	cmat* otffull=NULL;
	const long nloc=loc->nloc;
	long isafull=-1;
	if(opdbias&&dsumsq(opdbias)==0){
		opdbias=0;
	}
	if(!opdbias&&nsa>1&&area){
		real maxarea=0;
		for(long isa=0; isa<nsa; isa++){
			if(P(area,isa)>maxarea){
				maxarea=P(area,isa);
				isafull=isa;
			}
		}
		if(isafull>=0){
			genotf_do(&otffull, pttr, npsfx, npsfy, loc, amp?P(amp)+isafull*nloc:NULL, NULL, wvl, cov, pval);
		}
	}
	if(!*potf){
		*potf=ccellnew_same(nsa,1,npsfx,npsfy);
	}
	GENOTF_T data={*potf, loc, amp, opdbias, area, thres, wvl, npsfx, npsfy, nsa, pttr, cov, pval, isafull, otffull};
	thread_t* tdata=thread_prep(0, nsa, NCPU, genotf_wrap, &data);
	CALL_THREAD(tdata, 1);
	fprintf(stderr,"\n");
	free(tdata);
	cfree(otffull);
	dfree(B);
	free(pval[0].loc);
	free(pval);
}

/**
   Average spatially the 4-d covariance function to create a 2-d covariance
   function. For OPD f defined on points x (2-d coordinate), the 4-d covariance
   is simply <f'f> where f is vector form of the OPD and the average is over
   time. The 2-d covariance is additionally averaged over all the points so that
   B(r)=<f(x)'f(x+r)>_x,t To compute B, we first figure out the number of
   overlapping pairs of points for each r and then compute the averaging. When
   the amplitude is less than the threshold, the point does not count.

   @param[in] loc Point coordinates. Its map is created if not yet.
   @param[in] amp Amplitude on loc. NULL to use all points.
   @param[in] ampthres Points with amplitude below this threshold are excluded.
   @param[in] cov The 4-d covariance of nloc*nloc.
   @param[in] norm 1: average to compute the covariance. 0: sum to compute approximate PSD.
   @return Newly allocated 2-d covariance with the peak at the center. The caller frees it.
*/
dmat* mk2dcov(const loc_t* loc, const dmat* amp, real ampthres, const dmat* cov, int norm){
	if(loc->nloc!=NX(cov)||loc->nloc!=NY(cov)){
		error("loc and cov does not match. loc->nloc=%ld, cov is %ldx%ld\n", loc->nloc, NX(cov), NY(cov));
	}
	real xmin, xmax, ymin, ymax;
	long nloc=loc->nloc;
	real* locx=loc->locx;
	real* locy=loc->locy;
	dvecmaxmin(locx, nloc, &xmax, &xmin);
	dvecmaxmin(locy, nloc, &ymax, &ymin);
	real dx1=1./loc->dx;
	real dy1=1./loc->dy;
	long ncovx=(long)round((xmax-xmin)*dx1)*2;
	long ncovy=(long)round((ymax-ymin)*dy1)*2;
	dmat* cov2d=dnew(ncovx, ncovy);
	/*the following is adapted from gen_pval*/
	loc_create_map(loc);
	map_t* map=loc->map;
	long ncovx2=ncovx/2;
	long ncovy2=ncovy/2;
	long* map_x=mymalloc(loc->nloc, long);
	long* map_y=mymalloc(loc->nloc, long);
	for(long iloc=0; iloc<loc->nloc; iloc++){
		map_x[iloc]=(long)round((locx[iloc]-map->ox)*dx1);
		map_y[iloc]=(long)round((locy[iloc]-map->oy)*dy1);
	}
	for(long jm=0; jm<ncovy; jm++){
		long jm2=(jm-ncovy2);//peak in the center 
		/*long jm2=jm<ncovy2?jm:jm-ncovy;//peak in the corner */
		for(long im=0; im<ncovx; im++){
			long im2=(im-ncovx2);//peak in the center 
			/*long im2=im<ncovx2?im:im-ncovx; //peak in the corner */
			long count=0;
			real acc=0;
			for(long iloc=0; iloc<loc->nloc; iloc++){
				if(amp&&P(amp,iloc)<ampthres) continue;
				long ix=map_x[iloc]+im2;
				long iy=map_y[iloc]+jm2;
				long iloc2=(long)loc_map_get(map, ix, iy);
				if(iloc2>0&&(!amp||P(amp,iloc2-1)>=ampthres)){
					acc+=P(cov, iloc2-1, iloc);
					count++;
				}
			}
			if(count>0){
				if(norm){/*compute the covariance*/
					P(cov2d, im, jm)=acc/count;
				} else{/*compute approximate PSD.*/
					P(cov2d, im, jm)=acc;
				}
			}
		}
	}
	free(map_x);
	free(map_y);
	return cov2d;
}

