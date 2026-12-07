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
/**
   Miscellaneous routines.
*/
#include "libmisc.h"
#include "cure.h"
#include "accphi.h"
/**arcsec in unit of radian*/
const real AS2RAD=4.848136811095360e-06;
/**arcsec in unit of radian*/
const real MAS2RAD=4.848136811095360e-09;
/**radian in unit of arcsec*/
const real RAD2AS=206264.8062470964;
/**radian to milli-arcsecond*/
const real RAD2MAS=206264806.2470964;

/**
   add photon and read out noise.  pcalib part of bkgrnd is calibrated
   out. pcalib2 part of bkgrnd2 is calibrated out.

   @param[in,out] A The pixel intensity array
   @param[in,out] rstat The random stream
   @param[in] bkgrnd Real background in PDEs per pixel per frame
   @param[in] bkgrndc Removed background in PDEs per pixel per frame
   @param[in] bkgrnd2 Real background in PDEs of each pixel per frame. May be NULL.
   @param[in] bkgrnd2c Removed background in PDEs of each pixel per frame. May be NULL.
   @param[in] qe Pixel dependent Quantum Efficiency. May be NULL.
   @param[in] rne Read out noise per pixel per read
   @param[in] excess Excess noise factor. Values below 1 are treated as 1.
*/
void addnoise(dmat* A, rand_t* rstat, const real bkgrnd, const real bkgrndc, const dmat* bkgrnd2, const dmat* bkgrnd2c,
	const dmat* qe, const real rne, real excess){
	long np=NX(A)*NY(A);
	assert(!bkgrnd2||NX(bkgrnd2)*NY(bkgrnd2)==np);
	assert(!bkgrnd2c||NX(bkgrnd2c)*NY(bkgrnd2c)==np);
	assert(!qe||NX(qe)*NY(qe)==np);
	if(excess<1) excess=1;
	for(int ix=0; ix<np; ix++){
		real tot=P(A,ix)+bkgrnd+(bkgrnd2?P(bkgrnd2,ix):0);
		real corr=bkgrndc+(bkgrnd2c?P(bkgrnd2c,ix):0);
		real scale=1;
		if(qe){//detected photons are reduced by qe. scale is the flat-field correction.
			tot*=P(qe,ix);
			scale=1./P(qe,ix);
		}
		P(A,ix)=(randp(rstat, tot*excess)+tot*(1.-excess)+rne*randn(rstat))*scale-corr;
	}
}
/**
   Make a random stream, e.g., for addnoise() from Python, where rand_t cannot
   be allocated.

   @param[in] seed The seed.
   @return The random stream; free with rand_free().
*/
rand_t *rand_new(int seed){
	rand_t *rstat=mycalloc(1, rand_t);
	seed_rand(rstat, seed);
	return rstat;
}
/**
   Free a random stream made by rand_new().

   @param[in] rstat The random stream.
*/
void rand_free(rand_t *rstat){
	free(rstat);
}
/**
   Add noise to gradients according to neal, which is LL' decomposition of the sanea

   @param[in,out] grad Gradients of 2*nsa with all x gradients first. Noise is added to it.
   @param[in] neal nsa*3: the xx, yy, and xy elements of the lower triangular cholesky factor of NEA (radian).
   @param[in,out] srand The random stream.
*/
void addnoise_grad(dmat* grad, const dmat* neal, rand_t* srand){
	const long nsa=NX(neal);
	assert(nsa*2==NX(grad)*NY(grad));
	const real* neax=PCOL(neal, 0);
	const real* neay=PCOL(neal, 1);
	const real* neaxy=PCOL(neal, 2);
	real* restrict ggx=P(grad);
	real* restrict ggy=ggx+nsa;
	for(long isa=0; isa<nsa; isa++){
		/*Preserve the random sequence. */
		real n1=randn(srand);
		real n2=randn(srand);
		real errx=neax[isa]*n1;
		real erry=neay[isa]*n2+neaxy[isa]*n1;/*cross term. */
		//if(isfinite(neax[isa])&&isfinite(neay[isa])){
			ggx[isa]+=errx;
			ggy[isa]+=erry;
		//}else{//zero out gradients if below threshold.
		//	ggx[isa]=0;
		//	ggy[isa]=0;
		//}
	}
}
/**
   Determine the CoG on multiple locations near the nominal position.

   For each spot, the peak is searched in a wsize*wsize window centered at the
   nominal position, then the CoG of the pixels above 20% (of the max-min range
   above the min) is computed in a wsize*wsize window centered at the peak. The
   windows are clipped by the image boundary. A spot whose search window is
   entirely outside of the image gets NAN position and zero intensity.

   @param[in,out] cg n*3 The determined position (in pixel) and total intensity. Allocated if NULL.
   The position is left unchanged if the thresholded sum does not exceed the threshold.
   @param[in] im 2-d array contains the image
   @param[in] loc n*2 array. contains the nominal position (in pixel) of each peak
   @param[in] wsize window size
   @return 0.
*/
int cog_multi(dmat** cg, const dmat* im, const dmat* loc, int wsize){
	if(!*cg){
		*cg=dnew(NX(loc), 3);
	}
	dmat* pcg=*cg;
	int wsize2=(wsize-1)/2;
	const int nx=(int)NX(im), ny=(int)NY(im);
	for(int iloc=0; iloc<NX(loc); iloc++){
		int cx=P(loc, iloc, 0);
		int cy=P(loc, iloc, 1);
		int cx2=cx, cy2=cy;
		real  cmax=-INFINITY, cmin=INFINITY;
		for(int jy=MAX(0, cy-wsize2); jy<=MIN(ny-1, cy+wsize2); jy++){
			for(int jx=MAX(0, cx-wsize2); jx<=MIN(nx-1, cx+wsize2); jx++){
				if(P(im, jx, jy)>cmax){
					cmax=P(im, jx, jy);
					cx2=jx;
					cy2=jy;
				}
				if(P(im, jx, jy)<cmin){
					cmin=P(im, jx, jy);
				}
			}
		}
		//Invalid subimage (outside of the image)
		if(cmax==-INFINITY){
			P(pcg, iloc, 0)=NAN;
			P(pcg, iloc, 1)=NAN;
			P(pcg, iloc, 2)=0;
			continue;
		}
		real thres=cmax*0.2+cmin*0.8;
		real sum=0, sumx=0, sumy=0;
		for(int jy=MAX(0, cy2-wsize2); jy<=MIN(ny-1, cy2+wsize2); jy++){
			for(int jx=MAX(0, cx2-wsize2); jx<=MIN(nx-1, cx2+wsize2); jx++){
				real val=P(im, jx, jy);
				if(val>thres){
					sum+=val;
					sumx+=val*jx;
					sumy+=val*jy;
				}
			}
		}
		P(pcg, iloc, 2)=sum;
		if(sum>thres){
			P(pcg, iloc, 0)=sumx/sum;
			P(pcg, iloc, 1)=sumy/sum;
		}
	}
	return 0;
}


/**
   Calibrate the distortion as measured using interaction matrix.

   @param[in] GA Measured interaction matrix
   @param[in,out] propdata See accphi.h. locin is the actuator grid and locout the subaperture grid.
   Defaults are filled by prop_prep().
   @param[in] maxorder Maximum order. See dpoly2fit().
   @return Newly allocated distortion coefficients as from dpoly2fit(), or NULL if the layer is above the guide star.
   The caller frees it.
*/
dmat* loc_calib(const dsp* GA, propdata_t *propdata, int maxorder){
	const loc_t *aloc=propdata->locin;
	const loc_t *saloc=propdata->locout;

	//static int count=-1; count++;
	if(NX(GA)!=saloc->nloc*2||NY(GA)!=aloc->nloc){
		error("GA, aloc, and saloc does not match\n");
		return NULL;
	}
	real dispx, dispy, alpha, scale;
	if(!prop_prep(&dispx, &dispy, &alpha, &scale, propdata)){
		dbg("Layer is above guide star\n");
		return NULL;
	}
	const int period0=10;//period of poking on saloc
	const real stroke=1e-6; //stroke of poke

	const real sigma=period0/6.*saloc->dx;//width of poke (on saloc)
	const real denom=2*pow(sigma*scale, 2);
	const int period=round(period0*scale);
	const real periodx=aloc->dx*period;
	const real periody=aloc->dy*period;

	//Determine actuators offset from origin.
	const real xoff=fmod(aloc->locx[0], aloc->dx);
	const real yoff=fmod(aloc->locy[0], aloc->dy);

	const real diam=loc_diam(saloc); //size of aperture

	const real thres=pow((diam-MAX(periodx, periody))*0.5, 2);
	const real thres2=pow(aloc->dx*0.0001, 2);
	real saminx=saloc->nloc?saloc->locx[0]:0;
	real saminy=saloc->nloc?saloc->locy[0]:0; //origin of saloc
	for(int iloc=0; iloc<saloc->nloc; iloc++){
		if(saminx>saloc->locx[iloc]){
			saminx=saloc->locx[iloc];
		}
		if(saminy>saloc->locy[iloc]){
			saminy=saloc->locy[iloc];
		}
	}
	//First, create a poke pattern and record valid poking locations
	dmat* opd=dnew(aloc->nloc, 1);
	dmat* gloc=dnew(diam*diam*scale*scale/(periodx*periody), 2);
	int ng=0;
	//From saloc to aloc: scaloc*scale+displace
	for(int iloc=0; iloc<aloc->nloc; iloc++){
	//Location of closest poke. Make sure it is on actuator.
		real locx0=round((aloc->locx[iloc]-xoff)/periodx)*periodx+xoff;
		real locy0=round((aloc->locy[iloc]-yoff)/periody)*periody+yoff;
		//Gaussian peak
		real R1=pow(aloc->locx[iloc]-locx0, 2)+pow(aloc->locy[iloc]-locy0, 2);
		P(opd, iloc)=stroke*exp(-R1/denom);

		if(R1<thres2){//This is the actuator being poked, compute poke index on saloc+cure
			real sax=(locx0-dispx)/scale;
			real say=(locy0-dispy)/scale;
			real RR=sax*sax+say*say;
			if(RR<thres){//Only use if fully inside aperture
				P(gloc, ng, 0)=(sax-saminx)/saloc->dx;
				P(gloc, ng, 1)=(say-saminy)/saloc->dy;
				ng++;
				if(ng==NX(gloc)){
					dresize(gloc, NX(gloc)*2, NY(gloc));
				}
			}
		}
	}
	dresize(gloc, ng, 2);

	//Calculate gradients for this poke pattern.
	dmat* gg=NULL;
	dspmm(&gg, GA, opd, "nn", 1);
	dfree(opd);
	dmat* opd2=NULL;
	//Use cure to reconstruct OPD of poke pattern
	cure_loc(&opd2, gg, saloc);
	dfree(gg);
	dmat* cg=NULL;
	//Determine actual poke position using CoG.
	cog_multi(&cg, opd2, gloc, period-2);

	dfree(opd2);
	//convert to metrix coordinate. Remove invalid apertures

	real imax;//max of sub-image intensity
	dvecmaxmin(PCOL(cg, 2), NX(cg), &imax, 0);
	imax*=0.4;//threshold to keep
	int jloc=0;
	for(int iloc=0; iloc<NX(gloc); iloc++){
		if(P(cg, iloc, 2)>imax){//only keep valid apertures
			P(gloc, jloc, 0)=P(gloc, iloc, 0)*saloc->dx+saminx;
			P(gloc, jloc, 1)=P(gloc, iloc, 1)*saloc->dy+saminy;
			P(cg, jloc, 0)=P(cg, iloc, 0)*saloc->dx+saminx;
			P(cg, jloc, 1)=P(cg, iloc, 1)*saloc->dy+saminy;
			jloc++;
		}
	}
	dresize(gloc, jloc, 2);
	dresize(cg, jloc, 2);

	//Determine distortion parameter.
	dmat* coeff=dpoly2fit(cg, gloc, maxorder);

	dfree(gloc);
	dfree(cg);

	return coeff;
}





/**
   Compare the first element of two double pairs for qsort in ascending order.

   @param[in] a Pointer to the first pair.
   @param[in] b Pointer to the second pair.
   @return -1, 0, or 1 if the first element of a is less than, equal to, or greater than that of b.
*/
static int compare_dbl2_ascend(const void *a, const void *b){
	const real va=((const real *)a)[0];
	const real vb=((const real *)b)[0];
	return (va>vb)-(va<vb);
}
/**
   Prepare data structure to plot WFE vs field angle.
   Use together with wfe_fov_fill()

   @param[in] thetax Field angle along x of each evaluation direction.
   @param[in] thetay Field angle along y of each evaluation direction.
   @param[in] unit Scaling to convert field angle to the plotting unit.
   @param[in] npath Number of simulation directories
   @param[in] nwvl Number of wavelengths for Strehl plotting. 0 to skip.
   @return Newly allocated cell with sorted direction index, and radius vs WFE (total and high order) and Strehl
   for each path, or NULL if there is only one direction. The caller frees it.
*/
dccell *wfe_fov_prep(const dmat *thetax, const dmat *thetay, real unit, int npath, int nwvl){
	const int nevl=(int)PN(thetax);
	if(nevl<=1) return NULL;
	dccell *reseach=dccellnew(3+(nwvl?1:0), 1);
	P(reseach, 0)=dcellnew_same(1, 1, nevl, 1);//CL vs dir indexing
	P(reseach, 1)=dcellnew_same(npath, 1, nevl, 2);//CL vs dir WEF
	P(reseach, 2)=dcellnew_same(npath, 1, nevl, 2);//CL vs dir WEF
	if(nwvl) P(reseach, 3)=dcellnew_same(nwvl, npath, nevl, 2);//CL vs dir Strehl
	// sort evaluation directions
	dmat *tmp=dnew(2, nevl);
	for(int ievl=0; ievl<nevl; ievl++){
		real r=RSS(P(thetax, ievl), P(thetay, ievl))*unit;
		P(tmp, 0, ievl)=r;
		P(tmp, 1, ievl)=ievl;//mark direction
	}
	qsort(P(tmp), NY(tmp), 2*sizeof(real), compare_dbl2_ascend);
	for(int ievl=0; ievl<nevl; ievl++){
		P(P(P(reseach, 0), 0), ievl, 0)=P(tmp, 1, ievl);//index
		for(int ipath=0; ipath<npath; ipath++){
			P(P(P(reseach, 1), ipath), ievl, 0)=P(tmp, 0, ievl);	
			P(P(P(reseach, 2), ipath), ievl, 0)=P(tmp, 0, ievl);	
			for(int iwvl=0; iwvl<nwvl; iwvl++){//for Strehl plotting
				P(P(P(reseach, 3), iwvl, ipath), ievl, 0)=P(tmp, 0, ievl);
			}
		}
	}
	dfree(tmp);
	
	return reseach;
}
/**
   Compute RMS WFE for each direction.
   Use together with wfe_fov_prep()

   @param[in,out] reseach Data structure from wfe_fov_prep(). The WFE (nm) of path ipath is filled.
   @param[in] clep Closed loop wavefront error time history of each direction.
   @param[in] ipath Index of the simulation directory.
   @param[in] isim Number of time steps to use. 0 or negative to use all.
*/
void wfe_fov_fill(dccell *reseach, const dcell *clep, int ipath, int isim){
	if(!reseach || !clep) return;
	if(isim<=0) isim=(int)NY(P(clep,0));
	dmat *res=P(P(reseach, 1), ipath);
	dmat *res_ho=P(P(reseach, 2), ipath);
	const int nevl=(int)NX(res);
	int istart=MAX((int)(0.2*isim), 20);
	if(istart>=isim) istart=0;
	for(int ievl=0; ievl<nevl; ievl++){
		int jevl=(int)P(P(P(reseach, 0), 0), ievl);
		P(res, ievl, 1)=0;
		P(res_ho, ievl, 1)=0;
		for(int i=istart; i<isim; i++){
			P(res, ievl, 1)+=P(P(clep, jevl),0,i);
			P(res_ho, ievl, 1)+=P(P(clep, jevl),2,i);
		}
		P(res, ievl, 1)=sqrt(P(res, ievl, 1)/(isim-istart))*1e9;
		P(res_ho, ievl, 1)=sqrt(P(res_ho, ievl, 1)/(isim-istart))*1e9;
	}
	//check directions of the same radius and average them.
	for(int ievl=0; ievl<nevl-1; ievl++){
		int jevl=ievl+1;
		for(; jevl<nevl; jevl++){
			if(fabs(P(res, ievl, 0)-P(res, jevl, 0))>1){
				break;
			}
		}
		if(jevl>ievl+1){//directions of the same radius
			real sum2=0;
			real sum2_ho=0;
			for(int i=ievl; i<jevl; i++){
				sum2+=pow(P(res, i, 1),2);
				sum2_ho+=pow(P(res_ho, i, 1),2);
			}
			sum2=sqrt(sum2/(jevl-ievl));
			sum2_ho=sqrt(sum2_ho/(jevl-ievl));
			for(int i=ievl; i<jevl; i++){
				P(res, i, 1)=sum2;
				P(res_ho, i, 1)=sum2_ho;
			}
		}
	}
	
}
/**
   Remove the projection onto modes: x = x - M * (PM * x).

   @param[in,out] x The vectors. Nothing is done if any of x, M, or PM is NULL.
   @param[in] M The modes.
   @param[in] PM The projection from a vector to the mode coefficients, e.g., the pseudo inverse of M.
*/
void remove_mode(dcell *x, const dcell *M, const dcell *PM){
	if(!x||!M||!PM) return;
	dcell *coeff=NULL;
	dcellmm(&coeff, PM, x, "nn", 1);
	dcellmm(&x, M, coeff, "nn", -1);
	dcellfree(coeff);
}
/**
   Size of the smallest square, centered at (nx/2, nx/2), that contains a
   fraction ee of the total intensity of a PSF (ensquared energy). The size has
   the same parity as nx, so that the square is centered on the same pixel.

   @param[in] psf The PSF, nx*nx, with the center at (nx/2, nx/2).
   @param[in] ee The fraction of the total intensity, in (0, 1].
   @param[in] total The total intensity, which may include the energy outside of
   the PSF array. 0: the sum of psf.
   @return The size of the square. nx if the PSF does not contain the fraction.
*/
long psf_ee_size(const dmat *psf, real ee, real total){
	const long nx=NX(psf);
	if(NY(psf)!=nx){
		error("psf should be square, but is %ldx%ld.\n", NX(psf), NY(psf));
	}
	if(!(ee>0&&ee<=1)){
		error("ee=%g should be in (0, 1].\n", ee);
	}
	if(!total) total=dsum(psf);
	//The square of size 2*ir+2-odd covers ring ir and those inside.
	const long cx=nx/2;
	const long odd=nx&1;
	dmat *ring=dnew((nx+1)/2, 1);
	for(long iy=0; iy<nx; iy++){
		const long ry=odd?labs(iy-cx):(iy>=cx?iy-cx:cx-iy-1);
		for(long ix=0; ix<nx; ix++){
			const long rx=odd?labs(ix-cx):(ix>=cx?ix-cx:cx-ix-1);
			P(ring, MAX(rx, ry))+=P(psf, ix, iy);
		}
	}
	const real thres=ee*total;
	real sum=0;
	long ir=0;
	for(; ir<NX(ring)-1; ir++){
		sum+=P(ring, ir);
		if(sum>=thres) break;
	}
	dfree(ring);
	return 2*ir+2-odd;
}
/**
   Photon flux of a star of a given magnitude.

   @param[in] bzero 2xn array of the zero magnitude flux of each band. Row 0 is
   the wavelength (m or um) and row 1 is the photon flux (per m^2 per second).
   @param[in] wvl Wavelength (m). The band closest to it is used, which must be within 50%.
   @param[in] mag Magnitude of the star.
   @return Photon flux (per m^2 per second) above the atmosphere.
*/
real mag2flux(const dmat *bzero, real wvl, real mag){
	if(NX(bzero)!=2){
		error("bzero dimension is %ldx%ld, nx must be 2.\n", NX(bzero), NY(bzero));
	}
	int iwvl2=0;
	real wvldiff2=INFINITY;
	for(int iwvl=0; iwvl<NY(bzero); iwvl++){
		real wvli=P(bzero, 0, iwvl);
		if(wvli>1e-3){
			wvli*=1e-6;//convert from um to m.
		}
		real wvldiff=fabs(wvli-wvl);
		if(wvldiff<wvldiff2){
			wvldiff2=wvldiff;
			iwvl2=iwvl;
		}
	}
	if(wvldiff2>fabs(wvl)*0.5){
		error("wvl=%g is not found in bzero\n", wvl);
	}

	return pow(10, -0.4*mag)*P(bzero, 1, iwvl2);
}
/**
   Return the name of the photometric band (U, B, ..., L) closest to wvl.
   wvl may be in m, um, or nm. The returned string is static.

   @param[in] wvl Wavelength in m, um, or nm.
   @return Static string of the band name. Do not free.
*/
const char *wvl2band(real wvl){
	if(wvl<0.01){
		wvl*=1e6; //m -> um
	}else if(wvl>100){
		wvl*=1e-3; //nm->um
	}
	real wc[]={0.365,0.445,0.464,0.551,0.658,0.8,0.9,1.0,1.25,1.65,2.15,3.45};
	const char *n[]={"U","B","G","V","R","I","Z","Y","J","H","K","L"};
	size_t j=0;
	real dist=1;
	for(size_t i=0; i<sizeof(wc)/sizeof(real);i++){
		if(fabs(wc[i]-wvl)<dist){
			dist=fabs(wc[i]-wvl);
			j=i;
		}
	}
	return n[j];
}
