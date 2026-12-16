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
#define TIMING 0

#include "shwfs.h"
/*
  Timing results for TMT NFIRAOS case per LGS WFS:
  Embedding takes about 1 ms.
  FFT takes about 2 ms
  CCWM takes about 1ms
  realpart takes about 1ms

  Total takes about 12 ms.
*/


/**
   Embed amp*exp(2*pi*i*opd). input is nxin*nxin, output is nxout*nxout;
   One thread block per subaperture (bid_x()).

   @param[out] wvf Complex wavefront, nxout*nxout per subaperture. Only the
   center nxin*nxin region is written; the caller zeroes the rest.
   @param[in] opd OPD, nxin*nxin per subaperture.
   @param[in] amp Amplitude, same layout as opd.
   @param[in] wvl Wavelength (m).
   @param[in] nxin Input size along each dimension.
   @param[in] nxout Output size along each dimension.
*/
__global__ static void sa_embed_wvf_do(Comp* restrict wvf, const Real* restrict opd, const Real* restrict amp,
	const Real wvl, const int nxin, const int nxout){
	const int isa=bid_x();
	const int pad=(nxout-nxin)>>1;
	const int skipin=isa*nxin*nxin;
	const int skipout=isa*nxout*nxout+pad;
	const Real pi2l=2.f*M_PI/wvl;
	for(int iy=tid_y(); iy<nxin; iy+=bdim_y()){
		const int skipin2=skipin+iy*nxin;
		const int skipout2=skipout+(iy+pad)*nxout;
		for(int ix=tid_x(); ix<nxin; ix+=bdim_x()){
			/*test sinpi later */
			Real s, c;
			Z(sincos)(pi2l*opd[skipin2+ix], &s, &c);
			wvf[skipout2+ix].x=amp[skipin2+ix]*c;
			wvf[skipout2+ix].y=amp[skipin2+ix]*s;
		}
	}
}

/**
   Embed or crop an array to another array. Preserve corner. Only the four
   corner quadrants are written. One thread block per subaperture.

   @param[out] out Output, noutx*nouty per subaperture.
   @param[in] noutx Output size along x.
   @param[in] nouty Output size along y.
   @param[in] in Input, ninx*niny per subaperture.
   @param[in] ninx Input size along x.
   @param[in] niny Input size along y.
*/
__global__ static void sa_cpcorner_do(Comp* restrict out, int noutx, int nouty,
	const Comp* restrict in, int ninx, int niny){
	int nx, ny;
	ny=MIN(niny, nouty)>>1;
	nx=MIN(ninx, noutx)>>1;
	const int isa=bid_x();
	out+=isa*noutx*nouty;
	in+=isa*ninx*niny;
	for(int iy=tid_y(); iy<ny; iy+=bdim_y()){
		for(int ix=tid_x(); ix<nx; ix+=bdim_x()){
			out[iy*noutx+ix]=in[iy*ninx+ix];
			out[iy*noutx+(noutx-1-ix)]=in[iy*ninx+(ninx-1-ix)];
			out[(nouty-1-iy)*noutx+(noutx-1-ix)]=in[(niny-1-iy)*ninx+(ninx-1-ix)];
			out[(nouty-1-iy)*noutx+(ix)]=in[(niny-1-iy)*ninx+(ix)];
		}
	}
}

/**
   Embed or crop an array to another array. Preserve center. Only the
   overlapping region is written. One thread block per subaperture.

   @param[out] out Output, noutx*nouty per subaperture.
   @param[in] noutx Output size along x.
   @param[in] nouty Output size along y.
   @param[in] in Input, ninx*niny per subaperture.
   @param[in] ninx Input size along x.
   @param[in] niny Input size along y.
   @param[in] scale Scaling factor.
*/
__global__ void sa_cpcenter_do(Comp* restrict out, int noutx, int nouty,
	const Comp* restrict in, int ninx, int niny, Real scale){
	int nx, ny, nskipoutx, nskipouty, nskipinx, nskipiny;
	if(noutx<ninx){
		nx=noutx;
		nskipoutx=0;
		nskipinx=(ninx-noutx)>>1;
	} else{
		nx=ninx;
		nskipoutx=(noutx-ninx)>>1;
		nskipinx=0;
	}
	if(nouty<niny){
		ny=nouty;
		nskipouty=0;
		nskipiny=(niny-nouty)>>1;
	} else{
		ny=niny;
		nskipouty=(nouty-niny)>>1;
		nskipiny=0;
	}
	const int isa=bid_x();
	out+=isa*noutx*nouty+nskipouty*(noutx)+nskipoutx;
	in+=isa*ninx*niny+nskipiny*(ninx)+nskipinx;
	for(int iy=tid_y(); iy<ny; iy+=bdim_y()){
		for(int ix=tid_x(); ix<nx; ix+=bdim_x()){
			out[iy*noutx+ix].x=scale*Z(cuCreal)(in[iy*ninx+ix]);
			out[iy*noutx+ix].y=scale*Z(cuCimag)(in[iy*ninx+ix]);
		}
	}
}
/**
   abs2 to real: wvf=|wvf|^2*alpha in place. One thread block per subaperture.

   @param[in,out] wvf Complex array, nx*ny per subaperture.
   @param[in] nx Size along x.
   @param[in] ny Size along y.
   @param[in] alpha Scaling factor.
*/
__global__ static void sa_abs2real_do(Comp* wvf, const int nx, const int ny,Real alpha){
	const int isa=bid_x();
	wvf+=nx*ny*isa;
	for(int iy=tid_y(); iy<ny; iy+=bdim_y()){
		for(int ix=tid_x(); ix<nx; ix+=bdim_x()){
			Real r=Z(cuCreal)(wvf[iy*nx+ix]);
			Real i=Z(cuCimag)(wvf[iy*nx+ix]);
			wvf[iy*nx+ix].x=(r*r+i*i)*alpha;
			wvf[iy*nx+ix].y=0;
		}
	}
}
/**
   FFT Shift from complex to real: out+=alpha*fftshift(real(wvf)). One thread
   block per subaperture.

   @param[in,out] out Real output, nx*ny per subaperture, accumulated into.
   @param[in] wvf Complex input, nx*ny per subaperture.
   @param[in] nx Size along x.
   @param[in] ny Size along y.
   @param[in] alpha Scaling factor.
*/
__global__ static void sa_acc_real_fftshift_do(Real* restrict out, const Comp* restrict wvf,
	int nx, int ny, Real alpha){
	const int isa=bid_x();
	wvf+=nx*ny*isa;
	out+=nx*ny*isa;
	int nx2=nx>>1;
	int ny2=ny>>1;
	for(int iy=tid_y(); iy<ny2; iy+=bdim_y()){
		for(int ix=tid_x(); ix<nx2; ix+=bdim_x()){
			out[ix+iy*nx]+=alpha*Z(cuCreal)(wvf[(ix+nx2)+(iy+ny2)*nx]);
			out[(ix+nx2)+(iy+ny2)*nx]+=alpha*Z(cuCreal)(wvf[ix+iy*nx]);
			out[ix+(iy+ny2)*nx]+=alpha*Z(cuCreal)(wvf[(ix+nx2)+iy*nx]);
			out[(ix+nx2)+iy*nx]+=alpha*Z(cuCreal)(wvf[ix+(iy+ny2)*nx]);
		}
	}
}
/**
   Multiple one array with another. OTFs contains repeated arrays each with notf
   numbers. if repeat is 1, dtfs is repeatd for each array.

   @param[in,out] otfs OTFs, notf per subaperture, multiplied in place.
   @param[in] notf Number of elements per subaperture.
   @param[in] dtfs Array to multiply, notf per subaperture or shared if repeat is set.
   @param[in] repeat Whether dtfs is shared by all subapertures.
*/
template <typename T, typename P>
__global__ static void sa_ccwm_do(T* otfs, const int notf, const P* dtfs, int repeat){
	const int isa=bid_x();
	int offset=notf*isa;
	T* restrict otf=otfs+offset;
	const P* dtf=repeat?dtfs:(dtfs+offset);
	for(int ix=tid_x(); ix<notf; ix+=bdim_x()){
		otf[ix]*=dtf[ix];
	}
}
/**
   Multiple each OTF with the weighted sum of two others: otf*=dtf1*wt1+dtf2*wt2.

   @param[in,out] otfs OTFs, notfx*notfy per subaperture, multiplied in place.
   @param[in] notfx Size along x.
   @param[in] notfy Size along y.
   @param[in] dtfs1 First array, notfx*notfy per subaperture or shared if repeat is set.
   @param[in] wt1 Weight of the first array.
   @param[in] dtfs2 Second array, same layout as dtfs1.
   @param[in] wt2 Weight of the second array.
   @param[in] repeat Whether dtfs1 and dtfs2 are shared by all subapertures.
*/
__global__ static void sa_ccwm2_do(Comp* otfs, const int notfx, const int notfy,
	const Comp* dtfs1, Real wt1, const Comp* dtfs2, Real wt2, int repeat){
	const int isa=bid_x();
	int offset=notfx*notfy*isa;
	Comp* restrict otf=otfs+offset;
	const Comp* dtf1=repeat?dtfs1:(dtfs1+offset);
	const Comp* dtf2=repeat?dtfs2:(dtfs2+offset);
	Comp temp;
	for(int iy=tid_y(); iy<notfy; iy+=bdim_y()){
		const int skip=iy*notfx;
		for(int ix=tid_x(); ix<notfx; ix+=bdim_x()){
			temp.x=Z(cuCreal)(dtf1[ix+skip])*wt1+Z(cuCreal)(dtf2[ix+skip])*wt2;
			temp.y=Z(cuCimag)(dtf1[ix+skip])*wt1+Z(cuCimag)(dtf2[ix+skip])*wt2;
			otf[ix+skip]*=temp;
		}
	}
}
/**
   Take the real part and accumulate to output: out+=alpha*real(in).

   @param[in,out] out Real output, ninx*niny per subaperture, accumulated into.
   @param[in] in Complex input, ninx*niny per subaperture.
   @param[in] ninx Size along x.
   @param[in] niny Size along y.
   @param[in] alpha Scaling factor.
*/
__global__ static void sa_acc_real_do(Real* out, const Comp* restrict in, int ninx, int niny, Real alpha){
	const int isa=bid_x();
	in+=isa*ninx*niny;
	out+=isa*ninx*niny;
	for(int iy=tid_y(); iy<niny; iy+=bdim_y()){
		for(int ix=tid_x(); ix<ninx; ix+=bdim_x()){
			out[ix+iy*ninx]+=Z(cuCreal)(in[ix+iy*ninx])*alpha;
		}
	}
}
/**
   Do the role of si for radial pixels. input psfr is sampled with notfx*notfy, with sampling dtheta.
   Output ints is sampled with pixpsax*pixpsay, at pixtheta.
   Uses bilinear interpolation of the real part of the input with optional
   rotation. One thread block per subaperture.

   @param[in,out] ints Subaperture images, pixpsax*pixpsay per subaperture, accumulated into.
   @param[in] pixpsax Number of pixels along x.
   @param[in] pixpsay Number of pixels along y.
   @param[in] pixoffx Pixel offset along x per subaperture (in pixels), or NULL.
   @param[in] pixoffy Pixel offset along y per subaperture (in pixels), or NULL.
   @param[in] pixthetax Pixel size along x (rad).
   @param[in] pixthetay Pixel size along y (rad).
   @param[in] otf Input PSF (real part used), notfx*notfy per subaperture, centered.
   @param[in] dtheta Sampling of the input (rad).
   @param[in] notfx Input size along x.
   @param[in] notfy Input size along y.
   @param[in] srot Rotation angle per subaperture, or NULL.
   @param[in] alpha Scaling factor.
*/
__global__ static void sa_si_rot_do(Real* restrict ints, int pixpsax, int pixpsay, const Real* pixoffx,
	const Real* pixoffy, Real pixthetax, Real pixthetay, const Comp* restrict otf, Real dtheta, int notfx, int notfy,
	const Real* restrict srot, Real alpha){
	int isa=bid_x();
	Real pxo=-(pixpsax*0.5-0.5+(pixoffx?pixoffx[isa]:0))*pixthetax;
	Real pyo=-(pixpsay*0.5-0.5+(pixoffy?pixoffy[isa]:0))*pixthetay;

	Real dispx=notfx/2;
	Real dispy=notfy/2;
	Real dtheta1=1.f/dtheta;
	Real sx=0, cx=1.f;
	if(srot){
		Z(sincos)(srot[isa], &sx, &cx);
	}
	ints+=isa*pixpsax*pixpsay;
	otf+=isa*notfx*notfy;
	for(int iy=tid_y(); iy<pixpsay; iy+=bdim_y()){
		Real y0=iy*pixthetay+pyo;
		for(int ix=tid_x(); ix<pixpsax; ix+=bdim_x()){
			Real x0=ix*pixthetax+pxo;
			Real x=(cx*x0-sx*y0)*dtheta1+dispx;
			Real y=(sx*x0+cx*y0)*dtheta1+dispy;
			int jx=Z(floor)(x); x=x-jx;
			int jy=Z(floor)(y); y=y-jy;
			if(jx>=0&&jx<notfx-1&&jy>=0&&jy<notfy-1){
				ints[iy*pixpsax+ix]+=alpha*((Z(cuCreal)(otf[jy*notfx+jx])*(1.-x)
					+Z(cuCreal)(otf[jy*notfx+jx+1])*x)*(1.-y)
					+(Z(cuCreal)(otf[(jy+1)*notfx+jx])*(1.-x)
						+Z(cuCreal)(otf[(jy+1)*notfx+jx+1])*x)*y);
				continue;
			}
			//At the edge, as mkh() (dtf si on CPU): the neighbors outside of the PSF are dropped and the weights of the others renormalized.
			Real sum=0, wtsum=0;
			for(int ky=0; ky<2; ky++){
				const int iy2=jy+ky;
				if(iy2<0||iy2>=notfy) continue;
				const Real wy=ky?y:1-y;
				for(int kx=0; kx<2; kx++){
					const int ix2=jx+kx;
					const Real wt=(kx?x:1-x)*wy;
					if(ix2>=0&&ix2<notfx&&wt>0){
						sum+=wt*Z(cuCreal)(otf[iy2*notfx+ix2]);
						wtsum+=wt;
					}
				}
			}
			if(wtsum>0){
				ints[iy*pixpsax+ix]+=alpha*sum/wtsum;
			}
		}
	}
}

/**
   Weight of the trigonometric interpolation of n samples at distance d (in
   samples) from a sample, as dirichlet() in aos/mkdtf.c. sind is sin(pi*d).
*/
__device__ static Real sa_dirichlet(Real d, Real sind, int n){
	const Real s=Z(sinpi)(d/n);
	if(s==0) return 1;
	return sind/(n*s)*((n&1)?1:Z(cospi)(d/n));
}
/**
   The interpolation weights of pixels at x0+ipix*dx (in samples) from nsample samples, npix*nsample.
*/
__device__ static void sa_dirichlet_tab(Real* wt, Real x0, Real dx, int npix, int nsample, int ith, int nth){
	for(int i=ith; i<npix*nsample; i+=nth){
		const int ipix=i/nsample, is=i-ipix*nsample;
		const Real d=x0+ipix*dx-is;
		wt[i]=sa_dirichlet(d, Z(sinpi)(d), nsample);
	}
}
/**
   Do the role of dtf_sample() of aos/mkdtf.c for pixels along x/y: evaluates
   the real part of the centered PSF (notfx*notfy, sampling dtheta) at the
   pixel centers exactly by trigonometric interpolation, separably along x and
   then y. One thread block per subaperture. The dynamic shared memory holds
   pixpsax*nch Real (the rows along y are done nch at a time), plus the weights
   pixpsax*notfx+pixpsay*notfy if tab is set (otherwise they are computed for
   each use).

   Parameters as sa_si_rot_do() without srot.
*/
__global__ static void sa_si_exact_do(Real* restrict ints, int pixpsax, int pixpsay, const Real* pixoffx,
	const Real* pixoffy, Real pixthetax, Real pixthetay, const Comp* restrict otf, Real dtheta, int notfx, int notfy,
	Real alpha, int tab, int nch){
	extern __shared__ Real sa_si_shm[];
	Real* tmp=sa_si_shm;//pixpsax*nch
	Real* wx=tab?tmp+pixpsax*nch:NULL;//pixpsax*notfx
	Real* wy=tab?wx+pixpsax*notfx:NULL;//pixpsay*notfy
	const int isa=bid_x();
	const Real dx=pixthetax/dtheta;
	const Real dy=pixthetay/dtheta;
	const Real x0=notfx/2-(pixpsax*0.5-0.5+(pixoffx?pixoffx[isa]:0))*dx;
	const Real y0=notfy/2-(pixpsay*0.5-0.5+(pixoffy?pixoffy[isa]:0))*dy;
	const int nth=bdim_x()*bdim_y();
	const int ith=tid_x()+tid_y()*bdim_x();
	ints+=isa*pixpsax*pixpsay;
	otf+=isa*notfx*notfy;
	if(tab){
		sa_dirichlet_tab(wx, x0, dx, pixpsax, notfx, ith, nth);
		sa_dirichlet_tab(wy, y0, dy, pixpsay, notfy, ith, nth);
		__syncthreads();
	}
	for(int j0=0; j0<notfy; j0+=nch){
		const int nj=min(nch, notfy-j0);
		for(int i=ith; i<pixpsax*nj; i+=nth){
			const int jy=i/pixpsax, ix=i-jy*pixpsax;
			const Real x=x0+ix*dx;
			const Real sinx=Z(sinpi)(x);
			Real sum=0;
			for(int jx=0; jx<notfx; jx++){
				const Real wt=tab?wx[ix*notfx+jx]:sa_dirichlet(x-jx, (jx&1)?-sinx:sinx, notfx);
				sum+=wt*Z(cuCreal)(otf[(j0+jy)*notfx+jx]);
			}
			tmp[i]=sum;
		}
		__syncthreads();
		for(int i=ith; i<pixpsax*pixpsay; i+=nth){
			const int iy=i/pixpsax, ix=i-iy*pixpsax;
			const Real y=y0+iy*dy;
			const Real siny=Z(sinpi)(y);
			Real sum=0;
			for(int jy=j0; jy<j0+nj; jy++){
				const Real wt=tab?wy[iy*notfy+jy]:sa_dirichlet(y-jy, (jy&1)?-siny:siny, notfy);
				sum+=wt*tmp[ix+(jy-j0)*pixpsax];
			}
			ints[i]+=alpha*sum;
		}
		__syncthreads();
	}
}
/**
   The DFT weight of frequency index k of n at the continuous sample index x, as
   dtf_dft_mat() in aos/mkdtf.c.
*/
__device__ static Comp sa_dft_wt(int k, Real x, int n){
	Comp wt;
	if(2*k==n){
		wt.x=Z(cospi)(x); wt.y=0;
	}else{
		const int jk=k<n/2?k:(k-n);
		Z(sincospi)(2*jk*x/n, &wt.y, &wt.x);
	}
	return wt;
}
/**
   Do the role of dtf_otf2ints() of aos/mkdtf.c for pixels along x/y: evaluates
   the image at the pixel centers directly from the OTF (peak in corner,
   multiplied by the nominal or ETF) by DFT, along x and then along y for the
   frequencies 0 to notfy/2 (the image is real). One thread block per
   subaperture. The dynamic shared memory holds pixpsax*nch Comp (the
   frequencies along y, nky=notfy/2+1, are done nch at a time), plus the weights
   pixpsax*notfx+pixpsay*nky if tab is set (otherwise they are computed for each
   use).

   Parameters as sa_si_rot_do() without srot, with otf the OTF.
*/
__global__ static void sa_otf2ints_do(Real* restrict ints, int pixpsax, int pixpsay, const Real* pixoffx,
	const Real* pixoffy, Real pixthetax, Real pixthetay, const Comp* restrict otf, Real dtheta, int notfx, int notfy,
	Real alpha, int tab, int nch){
	extern __shared__ Comp sa_dft_shm[];
	const int nky=notfy/2+1;
	Comp* tmp=sa_dft_shm;//pixpsax*nch
	Comp* wx=tab?tmp+pixpsax*nch:NULL;//pixpsax*notfx
	Comp* wy=tab?wx+pixpsax*notfx:NULL;//pixpsay*nky
	const int isa=bid_x();
	const Real dx=pixthetax/dtheta;
	const Real dy=pixthetay/dtheta;
	const Real x0=notfx/2-(pixpsax*0.5-0.5+(pixoffx?pixoffx[isa]:0))*dx;
	const Real y0=notfy/2-(pixpsay*0.5-0.5+(pixoffy?pixoffy[isa]:0))*dy;
	const int nth=bdim_x()*bdim_y();
	const int ith=tid_x()+tid_y()*bdim_x();
	ints+=isa*pixpsax*pixpsay;
	otf+=isa*notfx*notfy;
	if(tab){
		for(int i=ith; i<pixpsax*notfx; i+=nth){
			const int ix=i/notfx, kx=i-ix*notfx;
			wx[i]=sa_dft_wt(kx, x0+ix*dx, notfx);
		}
		for(int i=ith; i<pixpsay*nky; i+=nth){
			const int iy=i/nky, ky=i-iy*nky;
			wy[i]=sa_dft_wt(ky, y0+iy*dy, notfy);
		}
		__syncthreads();
	}
	for(int k0=0; k0<nky; k0+=nch){
		const int nk=min(nch, nky-k0);
		for(int i=ith; i<pixpsax*nk; i+=nth){
			const int ky=k0+i/pixpsax, ix=i-(ky-k0)*pixpsax;
			Real sr=0, si=0;
			for(int kx=0; kx<notfx; kx++){
				const Comp wt=tab?wx[ix*notfx+kx]:sa_dft_wt(kx, x0+ix*dx, notfx);
				const Comp o=otf[ky*notfx+kx];
				sr+=wt.x*o.x-wt.y*o.y;
				si+=wt.x*o.y+wt.y*o.x;
			}
			const Real scale=(ky==0||2*ky==notfy)?1:2;
			tmp[i].x=sr*scale;
			tmp[i].y=si*scale;
		}
		__syncthreads();
		for(int i=ith; i<pixpsax*pixpsay; i+=nth){
			const int iy=i/pixpsax, ix=i-iy*pixpsax;
			Real sum=0;
			for(int ky=k0; ky<k0+nk; ky++){
				const Comp wt=tab?wy[iy*nky+ky]:sa_dft_wt(ky, y0+iy*dy, notfy);
				const Comp t=tmp[ix+(ky-k0)*pixpsax];
				sum+=t.x*wt.x-t.y*wt.y;
			}
			ints[i]+=alpha*sum;
		}
		__syncthreads();
	}
}
/**
   Add tip/tilt to the OTF for each subaps. exp(-2*pi*sx/nx)*exp(-2*pi*sy/ny).
   peak of otf is in corner.

   @param[in,out] otf OTFs, nx*ny per subaperture, modified in place.
   @param[in] nx Size along x.
   @param[in] ny Size along y.
   @param[in] gx Tilt along x per subaperture.
   @param[in] gy Tilt along y per subaperture.
   @param[in] gscale Scaling factor converting gx, gy to shift in number of pixels.
*/
__global__ static void sa_add_otf_tilt_corner_do(Comp* restrict otf, int nx, int ny,
	const Real* restrict gx, const Real* restrict gy, Real gscale){
	int isa=bid_x();
	Real sx=gx[isa]*gscale;
	Real sy=gy[isa]*gscale;
	Comp* restrict otfi=otf+isa*nx*ny;
	for(int iy=tid_y(); iy<ny; iy+=bdim_y()){
		for(int ix=tid_x(); ix<nx; ix+=bdim_x()){
			Real phase=-2.f*M_PI*(+(Real)(ix-(ix*2>=nx?nx:0))/(Real)nx*sx
				+(Real)(iy-(iy*2>=ny?ny:0))/(Real)ny*sy);
			Real s, c;
			Z(sincos)(phase, &s, &c);
			Comp otfii=otfi[ix+iy*nx];
			otfi[ix+iy*nx].x=Z(cuCreal)(otfii)*c-Z(cuCimag)(otfii)*s;
			otfi[ix+iy*nx].y=Z(cuCreal)(otfii)*s+Z(cuCimag)(otfii)*c;
		}
	}
}
/**
   Make the work arrays and FFT plans in the current GPU. The inputs (amp,
   dtf, srot, pixoffx, pixoffy, lltamp) are assigned by the caller.

   @param[in] lenslet The lenslet array (pts, areascale).
   @param[in] det The detector (pixels, OTF size, embfac, and the wavelength of each dtf).
   @param[in] uplink The launched beam (pts). NULL: no uplink.
   @param[in] nwvl Number of wavelengths.
   @param[in] psfout_ Whether the complex PSF will be output (wvfout of ints()).
   @param[in] pistat Whether the PSF without tip/tilt will be output (pistatout of ints()).
   @param[in] stream_ Stream to use. NULL to make one.
*/
cushwfs_t::cushwfs_t(const shwfs_lenslet_t* lenslet, const shwfs_det_t* det, const beam_t* uplink,
	int nwvl, int psfout_, int pistat, stream_t* stream_)
	:igpu(0), stream_own(NULL), pstream(stream_), nlx(0), nlwvf(0), lltdx(0),
	plan_wvf(0), plan_psf(0), lltplan_wvf(0), lltplan_lotfc(0), lltplan_lotfc2(0), i0sumsum(0), rne(0), bkgrnd(0), bkgrndc(0), rbsum(0){
	igpu=cu_device();
	if(!pstream){
		stream_own=new stream_t;
		pstream=stream_own;
	}
	const pts_t* pts=lenslet->pts;
	const int embfac=det->embfac?det->embfac:2;
	nsa=pts->nsa;
	nx=pts->nxsa;
	nwvf=nx*embfac;
	notfx=det->notfx;
	notfy=det->notfy;
	pixpsax=det->pixpsax;
	pixpsay=det->pixpsay;
	pixthetax=det->pixthetax;
	pixthetay=det->pixthetay;
	dx=pts->dx;
	areascale=lenslet->areascale?lenslet->areascale:1;
	wvl.init(nwvl, 1);
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		wvl[iwvl]=det->dtf[iwvl].wvl;
	}
	/*limit the number of subapertures in each batch to less than 1024
	  to save memory. The speed is actually a tiny bit faster for NFIRAOS.*/
	msa=(nsa>1024)?((int)ceil((Real)nsa/(Real)(nsa/800))):nsa;
	/*CUFFTW is row major. */
	int nwvf2[2]={nwvf, nwvf};
	int notf2[2]={notfy, notfx};
	plan_wvf=cu_fft_plan_many(nwvf2, msa, *pstream);
	wvf=cucmat(nwvf*nwvf, msa);
	if(notfx==nwvf&&notfx==notfy){
		plan_psf=plan_wvf;
	} else{
		plan_psf=cu_fft_plan_many(notf2, msa, *pstream);
		psfw=cucmat(notfx*notfy, msa);
	}
	if(psfout_){
		psfout=cucmat(notfx*notfy, msa);
	}
	if(pistat){
		psfstat=cucmat(notfx*notfy, msa);
	}
	if(uplink){
		nlx=uplink->pts->nxsa;
		lltdx=uplink->pts->dx;
		nlwvf=nlx*embfac;
		int nlwvf2[2]={nlwvf, nlwvf};
		lltwvf=cucmat(nlwvf, nlwvf);
		lltplan_wvf=cu_fft_plan_many(nlwvf2, 1, *pstream);
		if(nlwvf!=nwvf){
			lltotfc2=cucmat(nwvf, nwvf);
			lltplan_lotfc2=cu_fft_plan_many(nwvf2, 1, *pstream);
		}else{
			lltplan_lotfc2=lltplan_wvf;
		}
		if(nwvf!=notfx||notfx!=notfy){
			lltotfc=cucmat(notfx, notfy);
			lltplan_lotfc=cu_fft_plan_many(notf2, 1, *pstream);
		}else{
			lltplan_lotfc=lltplan_lotfc2;
		}
	}
}
/**
   Destroy the FFT plans and the stream made here. Call with the device of the
   data current.
*/
cushwfs_t::~cushwfs_t(){
	if(plan_psf&&plan_psf!=plan_wvf) cu_fft_free(plan_psf);
	if(plan_wvf) cu_fft_free(plan_wvf);
	if(lltplan_lotfc&&lltplan_lotfc!=lltplan_lotfc2) cu_fft_free(lltplan_lotfc);
	if(lltplan_lotfc2&&lltplan_lotfc2!=lltplan_wvf) cu_fft_free(lltplan_lotfc2);
	if(lltplan_wvf) cu_fft_free(lltplan_wvf);
	delete stream_own;
}
/**
   Physical optics images of the subapertures, as shwfs_ints(). The images are
   formed by FFT of the subaperture wavefront, multiplied (as OTF) with the
   uplink OTF and the DTF or ETF, and sampled onto the pixels.

   @param[in,out] ints Subaperture images, one per subaperture, accumulated into. Not used if empty.
   @param[in] phiout OPD (m) on lenslet->pts in device memory.
   @param[in] uplink_opd OPD (m) of the uplink on its pts. NULL: the uplink is not included.
   @param[in] etf2wt Weight of the second ETF (dtf[].etf[1]) if it exists.
   @param[in] siglev Photons per frame of a fully illuminated subaperture.
   @param[in] wvlwts Fraction of the photons in each wavelength.
   @param[out] wvfout Complex PSF of each subaperture and wavelength (nsa*nwvl), if not NULL or empty.
   @param[in,out] pistatout PSF without tip/tilt of each subaperture and wavelength, accumulated into, if not NULL or empty.
   @param[in] gradref Gradients whose tip/tilt is removed from the PSF of pistatout.
   @param[in] pistat_corner Whether pistatout has the peak in the corner (otherwise in the center).
*/
void cushwfs_t::ints(curcell& ints, const Real* phiout, const curmat* uplink_opd, real etf2wt, Real siglev, const dmat* wvlwts,
	cuccell* pwvfout, curcell* ppistatout, const curmat* gradref, int pistat_corner){
	stream_t& stream=*pstream;
	const int nwvl=wvl.N();
	const Real* ppixoffx=pixoffx?pixoffx():NULL;
	const Real* ppixoffy=pixoffy?pixoffy():NULL;
	const Real* psrot=srot?srot():NULL;
	cuccell wvfout;
	if(pwvfout) wvfout=*pwvfout;
	curcell pistatout;
	if(ppistatout) pistatout=*ppistatout;
	const int wvf_nx=notfx/2+2;//was notf/2
	const int wvf_ny=notfy/2+2;//was notf/2
	const Real norm_psf=sqrt(areascale)/((Real)nx*nwvf);
	const Real norm_pistat=norm_psf*norm_psf/((Real)notfx*notfy);
	const Real norm_ints=siglev*norm_psf*norm_psf/((Real)notfx*notfy);
	cucmat lotfc, lotfc2, lwvf;
	curmat lltopd;
	if(uplink_opd&&nlx){
		lltopd=*uplink_opd;
		lwvf=lltwvf;
	}
	real wt1=0, wt2=0;//weights of the ETFs. Both 0: the DTF nominal is used.
	if(dtf&&dtf[0].etf[0].etf){
		if(dtf[0].etf[1].etf){
			wt2=etf2wt;
			wt1=1.-wt2;
		}else{
			wt1=1;
		}
	}
	/* Now begin physical optics preparation*/
	cucmat& psf=psfw?psfw:wvf;
	/* Now begin physical optics  */
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		const Real wvli=wvl[iwvl];
		const Real dtheta=wvli/(nwvf*dx);
		if(lltopd){ /*First calculate LOTF */
			lwvf.Zero(stream);
			//Embed OPD to complex wavefront
			sa_embed_wvf_do<<<1, dim3(16, 16), 0, stream>>>(lwvf, lltopd, lltamp, wvli, nlx, nlwvf);
			/*Turn to PSF. peak in corner */
			CUFFT(lltplan_wvf, lwvf, CUFFT_FORWARD);
			sa_abs2real_do<<<1, dim3(16, 16), 0, stream>>>(lwvf, nlwvf, nlwvf, 1./(Real)(nlwvf*nlwvf));
			int islotf=0;//whether lotfc contains OTF
			if(nlwvf!=nwvf){//need to embed/crop uplink OTF
				/* uplink has different aperture size than LGS subaperture, but
				the same spatial and OTF sampling. Crop or pad OTF toget to get
				the same PSF/OTF sampling.*/
				islotf=1; CUFFT(lltplan_wvf, lwvf, CUFFT_INVERSE);/*Turn to OTF. peak in corner*/
				lotfc2=lltotfc2;
				sa_cpcorner_do<<<1, dim3(16, 16), 0, stream>>>(lotfc2, nwvf, nwvf, lwvf, nlwvf, nlwvf);
			}else{
				lotfc2=lwvf;
			}
			if(nwvf!=notfx||notfx!=notfy){//need to embed/crop uplink PSF
				if(islotf){///*Turn to PSF. peak in corner*/
					islotf=0; CUFFT(lltplan_lotfc2, lotfc2, CUFFT_FORWARD);
					Scale(lotfc2, 1./((Real)nwvf*nwvf), stream);
				}
				lotfc=lltotfc;
				lotfc.Zero(stream);
				sa_cpcorner_do<<<1, dim3(16, 16), 0, stream>>>(lotfc, notfx, notfy, lotfc2, nwvf, nwvf);
			}else{
				lotfc=lotfc2;
			}
			if(!islotf){
				islotf=1; CUFFT(lltplan_lotfc, lotfc, CUFFT_INVERSE);
			}
		}

		for(int isa=0; isa<nsa; isa+=msa){
			ctoc_init(30);
			int ksa=MIN(msa, nsa-isa);/*total number of subapertures left to do. */
			/*embed amp/opd to wvf */
			wvf.Zero(stream);
			if(psf()!=wvf()){
				psf.Zero(stream);
			}
			sa_embed_wvf_do<<<ksa, dim3(16, 16), 0, stream>>>
				(wvf, phiout+isa*nx*nx, amp()+isa*nx*nx, wvli, nx, nwvf);
			ctoc("embed");//0.7 ms
			/* turn to complex psf, peak in corner */
			CUFFT(plan_wvf, wvf, CUFFT_FORWARD);
			/* copy big psf to smaller psf covering detector focal plane. */
			if(psf()!=wvf()){
				sa_cpcorner_do<<<ksa, dim3(16, 16), 0, stream>>>
					(psf, notfx, notfy, wvf, nwvf, nwvf);
			}
			ctoc("psf");//1.1ms
			if(wvfout){
				cuzero(psfout, stream);
				CUFFT2(plan_psf, psf, psfout, CUFFT_INVERSE);
				sa_cpcenter_do<<<ksa, dim3(16, 16), 0, stream>>>
					(wvfout[isa+nsa*iwvl], wvf_nx, wvf_ny,
						psfout, notfx, notfy, norm_psf/((Real)nwvf*nwvf));//not notfx*notfy: the PSF is padded from nwvf. Same as CPU.
			}
			/* abs2 part to real, peak in corner */
			sa_abs2real_do<<<ksa, dim3(16, 16), 0, stream>>>(psf, notfx, notfy, 1);
			ctoc("abs2real");//0.8ms
			
			/* turn to otf. peak in corner */
			CUFFT(plan_psf, psf, CUFFT_FORWARD);
			ctoc("fft to OTF");//3.7 ms for notf=84. 2.6 ms for 70. 0.7ms for 64.
			if(pistatout){
				cu_d2d(psfstat(), psf(), (size_t)notfx*notfy*ksa, stream);
				if(gradref){
					sa_add_otf_tilt_corner_do<<<ksa, dim3(16, 16), 0, stream>>>
						(psfstat, notfx, notfy, (*gradref)()+isa, (*gradref)()+nsa+isa, -1.f/dtheta);
				}
				CUFFT(plan_psf, psfstat, CUFFT_INVERSE);/*back to PSF. peak in corner*/
				if(pistat_corner){/*want peak in corner*/
					sa_acc_real_do<<<ksa, dim3(16, 16), 0, stream>>>
						(pistatout[isa+nsa*iwvl], psfstat, notfx, notfy, norm_pistat);
				} else{/*want peak in center*/
					sa_acc_real_fftshift_do<<<ksa, dim3(16, 16), 0, stream>>>
						(pistatout[isa+nsa*iwvl], psfstat, notfx, notfy, norm_pistat);
				}
			}
			if(lltopd){/*multiply with uplink otf. */
				sa_ccwm_do<<<ksa, 256, 0, stream>>>(psf(), notfx*notfy, lotfc(), 1);
				ctoc("ccwm with lotfc");//0.66 ms
			}
			
			if(ints){
				/*now we have otf. multiply with etf, dtf. */
				if(wt2){
					sa_ccwm2_do<<<ksa, dim3(16, 16), 0, stream>>>
						(psf, notfx, notfy, dtf[iwvl].etf[0].etf.Col(isa), wt1, dtf[iwvl].etf[1].etf.Col(isa), wt2, 0);
					ctoc("ccwm2");
				} else if(wt1){
					sa_ccwm_do<<<ksa, 256, 0, stream>>>
						(psf(), notfx*notfy, dtf[iwvl].etf[0].etf.Col(isa), 0);
					ctoc("ccwm");//0.97 ms
				}else if(dtf[iwvl].nominal){
					/*multiply with nominal only if there is no etf. nominal is fused to etf otherwise*/
					int repeat=0;
					Real* pnominal=0;
					if(dtf[iwvl].nominal.Ny()==1){
						repeat=1;
						pnominal=dtf[iwvl].nominal.Col(0);
					} else{
						repeat=0;
						pnominal=dtf[iwvl].nominal.Col(isa);
					}
					sa_ccwm_do<<<ksa, 256, 0, stream>>>
						(psf(), notfx*notfy, pnominal, repeat);
					ctoc("nominal");
				}
				if(!DTF_FFT&&!psrot){/*evaluate the pixels from the OTF*/
					const int nky=notfy/2+1;
					const size_t ntab=pixpsax*notfx+pixpsay*nky;
					const int tab=(pixpsax*nky+ntab)*sizeof(Comp)<=48*1024;
					//without the weights, the frequencies along y are done in chunks that fit.
					const int nch=tab?nky:MIN(nky, (int)(48*1024/sizeof(Comp)/pixpsax));
					const size_t nshm=(pixpsax*nch+(tab?ntab:0))*sizeof(Comp);
					sa_otf2ints_do<<<ksa, dim3(16, 16), nshm, stream>>>
						(ints[isa], pixpsax, pixpsay, ppixoffx?ppixoffx+isa:NULL, ppixoffy?ppixoffy+isa:NULL,
							pixthetax, pixthetay, psf, dtheta, notfx, notfy,
							norm_ints*P(wvlwts, iwvl), tab, nch);
					ctoc("dft");
				}else{
					/*back to spatial domain. */
					CUFFT(plan_psf, psf, CUFFT_INVERSE);
					ctoc("fft");//3.7 ms
					if(psrot){//radial pixels
						sa_si_rot_do<<<ksa, dim3(16, 16), 0, stream>>>
							(ints[isa], pixpsax, pixpsay, ppixoffx?ppixoffx+isa:NULL, ppixoffy?ppixoffy+isa:NULL,
								pixthetax, pixthetay, psf, dtheta, notfx, notfy, psrot+isa,
								norm_ints*P(wvlwts, iwvl));
					}else{
						const size_t ntab=pixpsax*notfx+pixpsay*notfy;
						const int tab=(pixpsax*notfy+ntab)*sizeof(Real)<=48*1024;
						//without the weights, the rows along y are done in chunks that fit.
						const int nch=tab?notfy:MIN(notfy, (int)(48*1024/sizeof(Real)/pixpsax));
						const size_t nshm=(pixpsax*nch+(tab?ntab:0))*sizeof(Real);
						sa_si_exact_do<<<ksa, dim3(16, 16), nshm, stream>>>
							(ints[isa], pixpsax, pixpsay, ppixoffx?ppixoffx+isa:NULL, ppixoffy?ppixoffy+isa:NULL,
								pixthetax, pixthetay, psf, dtheta, notfx, notfy,
								norm_ints*P(wvlwts, iwvl), tab, nch);
					}
					ctoc("si");//0.1 ms
				}
				ctoc_final("shwfs ints");
			}/*if ints. */
		}/*for isa block loop */
	}/*for iwvl */
}

/**
   Apply matched filter. One thread block per subaperture. Requires
   3*bdim_x() Real shared memory. \todo this implementation relies on shared variable. It
   is probably causing competition.

   @param[out] grad Gradients. x at grad[isa] and y at grad[isa+nsa].
   @param[in] mtches Matched filter, 3 values (x, y, relative intensity; see mtch()) per pixel.
   @param[in] ints Subaperture images, pixpsa per subaperture.
   @param[in] sigmatch Signal level normalization: 0: none, 1: per subaperture
   by the relative intensity, 2: global by scale.
   @param[in] scale Global scaling factor. Used if sigmatch is 2.
   @param[in] pixpsa Number of pixels per subaperture.
   @param[in] nsa Total number of subapertures (stride between x and y).
   @param[in] rb 1: remove the residual background, bres plus b2 minus b2c, from the images (see mtch()).
   @param[in] bres Residual of the global background per pixel.
   @param[in] b2 Background image, pixpsa per subaperture. May be NULL.
   @param[in] b2c Background image removed by calibration, pixpsa per subaperture. May be NULL.
*/
__global__ static void
mtche_do(Real* restrict grad, Real(*mtches)[3], const Real* restrict ints,
	int sigmatch, Real scale, int pixpsa, int nsa, int rb, Real bres, const Real* b2, const Real* b2c){
	extern __shared__ Real g0[];
	Real* g[3];
	for(int i=0; i<3; i++){
		g[i]=g0+bdim_x()*i;
	}
	Real gs[3]={0,0,0};//accumulate in registers
	int isa=bid_x();
	ints+=isa*pixpsa;
	if(b2) b2+=isa*pixpsa;
	if(b2c) b2c+=isa*pixpsa;
	const Real(* const restrict mtche)[3]=mtches+pixpsa*isa;

	for(int ipix=tid_x(); ipix<pixpsa; ipix+=bdim_x()){
		Real im=ints[ipix];
		if(rb){
			im-=bres+(b2?b2[ipix]:0)-(b2c?b2c[ipix]:0);
		}
		gs[0]+=mtche[ipix][0]*im;
		gs[1]+=mtche[ipix][1]*im;
		gs[2]+=mtche[ipix][2]*im;
	}
	for(int i=0; i<3; i++){
		g[i][tid_x()]=gs[i];
	}
	for(int step=(bdim_x())>>1;step>0;step>>=1){
		__syncthreads();
		if(tid_x()<step){
			for(int i=0; i<3; i++){
				g[i][tid_x()]+=g[i][tid_x()+step];
			}
		}
	}
	__syncthreads();
	if(tid_x()<2){
		if(sigmatch==SIGMATCH_SA){/*normalize gradients by the relative intensity.*/
			Real scale_isa=1./g[2][0];
			if(!(scale_isa<10 && scale_isa > 0)) scale_isa=1;
			g[tid_x()][0]*=scale_isa;
		} else if(sigmatch==SIGMATCH_GLOBAL){/*normalize gradients according to subaperture averaged siglev.*/
			g[tid_x()][0]*=scale;
		}//else: do not normalize
		grad[isa+nsa*tid_x()]=g[tid_x()][0];
	}
}
/**
   Apply matched filter by launching mtche_do in batches of msa subapertures.

   @param[out] grad Gradients. x at grad[isa] and y at grad[isa+nsa].
   @param[in] mtches Matched filter, 3 values (x, y, relative intensity) per pixel.
   @param[in] ints Subaperture images, pixpsa per subaperture.
   @param[in] sigmatch Signal level normalization: 0: none, 1: per subaperture
   by the relative intensity, 2: global by scale.
   @param[in] scale Global scaling factor. Used if sigmatch is 2.
   @param[in] pixpsa Number of pixels per subaperture.
   @param[in] nsa Total number of subapertures (stride between x and y).
   @param[in] msa Maximum number of subapertures per kernel launch.
   @param[in] rb 1: remove the residual background from the images (see mtche_do()).
   @param[in] bres Residual of the global background per pixel.
   @param[in] b2 Background image, pixpsa per subaperture. May be NULL.
   @param[in] b2c Background image removed by calibration. May be NULL.
   @param[in] stream CUDA stream.
*/
static void
sa_mtche(Real* restrict grad, Real(*mtches)[3], const Real* restrict ints, int sigmatch,
	Real scale, int pixpsa, int nsa, int msa, int rb, Real bres, const Real* b2, const Real* b2c, cudaStream_t stream){
	for(int isa=0; isa<nsa; isa+=msa){
		int ksa=MIN(msa, nsa-isa);
		mtche_do<<<ksa, 16, 16*3*sizeof(Real), stream>>>
			(grad+isa, mtches+pixpsa*isa, ints+pixpsa*isa, sigmatch, scale, pixpsa, nsa,
				rb, bres, b2?b2+pixpsa*isa:NULL, b2c?b2c+pixpsa*isa:NULL);
	}
}
/**
   Sum nv values over the threads of a block by a tree reduction in a fixed
   order, so that the result does not change between runs (unlike atomicAdd).
   Each thread passes its partial sums in v; all threads must call it. The
   kernel must be launched with nv*bdim_x()*bdim_y() Real of dynamic shared
   memory. The result is valid in thread 0.

   @param[in,out] v Partial sums of this thread; the block sums in thread 0.
   @param[in] nv Number of values (at most 3).
*/
__device__ static void block_sum_fixed(Real* v, int nv){
	extern __shared__ Real part[];
	const int nth=bdim_x()*bdim_y();
	const int tid=tid_x()+tid_y()*bdim_x();
	for(int k=0; k<nv; k++) part[k*nth+tid]=v[k];
	__syncthreads();
	int p2=1;//largest power of 2 not exceeding nth
	while(p2*2<=nth) p2*=2;
	if(tid<nth-p2){//fold the remainder into the first p2 threads
		for(int k=0; k<nv; k++) part[k*nth+tid]+=part[k*nth+tid+p2];
	}
	__syncthreads();
	for(int step=p2>>1; step>0; step>>=1){
		if(tid<step){
			for(int k=0; k<nv; k++) part[k*nth+tid]+=part[k*nth+tid+step];
		}
		__syncthreads();
	}
	if(tid==0){
		for(int k=0; k<nv; k++) v[k]=part[k*nth];
	}
}
/**
   Apply windowed CoG. One thread block per subaperture; the sums use block_sum_fixed().

   @param[out] grad Gradients. x at grad[isa] and y at grad[isa+nsa].
   @param[in] ints Subaperture images, nx*ny per subaperture.
   @param[in] scale1 Common scaling of the denominator. Used if scale2 is set.
   @param[in] scale2 If not NULL, the denominator is replaced by scale1*scale2[isa].
   @param[in] nx Number of pixels along x.
   @param[in] ny Number of pixels along y.
   @param[in] pixthetax Pixel size along x (rad).
   @param[in] pixthetay Pixel size along y (rad).
   @param[in] nsa Number of subapertures.
   @param[in] cogmask Pixel weighting mask, nx*ny per subaperture.
   @param[in] bkgrnd Background to subtract from each pixel.
   @param[in] srot If not NULL, rotation angle of each subaperture (radial pixels).
*/
__global__ static void
wcog_do(Real* grad, const Real* restrict ints, Real scale1, Real* scale2, 
	int nx, int ny, Real pixthetax, Real pixthetay, int nsa, Real* cogmask, Real bkgrnd, Real* srot){
	Real sum[3]={0, 0, 0};
	int isa=bid_x();
	ints+=isa*nx*ny;
	cogmask+=isa*nx*ny;
	const Real cx=(nx-1)*0.5f;//moments about the center: replacing sum[0] by scale only scales the result.
	const Real cy=(ny-1)*0.5f;
	//loop can be replaced if block dimension matches nx, ny exactly.
	for(int iy=tid_y(); iy<ny; iy+=bdim_y()){
		for(int ix=tid_x(); ix<nx; ix+=bdim_x()){
			Real im=(ints[ix+iy*nx]-bkgrnd)*cogmask[ix+iy*nx];
			sum[0]+=im;
			sum[1]+=im*(ix-cx);
			sum[2]+=im*(iy-cy);
		}
	}
	block_sum_fixed(sum, 3);
	if(tid_x()==0&&tid_y()==0){
		if(scale2){
			Real sum2=scale1*scale2[isa];
			sum[0]=sum2; //replace intensity by constant.
		}
		if(sum[0]>0){
			Real gx=sum[1]/sum[0]*pixthetax;
			Real gy=sum[2]/sum[0]*pixthetay;
			if(srot){
				Real s, c;
				Z(sincos)(srot[isa], &s, &c);
				Real tmp=gx*c-gy*s;
				gy=gx*s+gy*c;
				gx=tmp;
			}
			grad[isa]=gx;
			grad[isa+nsa]=gy;
		} else{
			grad[isa]=0;
			grad[isa+nsa]=0;
		}
	}
}
/**
   Sum of the pixels that are included in CoG (above the threshold or weighted
   by the mask, after background subtraction) of each subaperture, in a fixed
   order (block_sum_fixed()). One thread block per subaperture.

   @param[out] res Sum of each subaperture in device memory.
   @param[in] ints Subaperture images, nx*ny per subaperture.
   @param[in] nxy Number of pixels per subaperture.
   @param[in] cogmask Pixel weighting mask, nxy per subaperture. If set, thres is ignored.
   @param[in] thres Pixels not exceeding thres after background subtraction are excluded.
   @param[in] bkgrnd Background to subtract from each pixel.
*/
__global__ static void
cogsum_do(Real* res, const Real* restrict ints, int nxy, const Real* cogmask, Real thres, Real bkgrnd){
	Real sum=0;
	ints+=bid_x()*nxy;
	if(cogmask) cogmask+=bid_x()*nxy;
	for(int i=tid_x()+tid_y()*bdim_x(); i<nxy; i+=bdim_x()*bdim_y()){
		Real im=ints[i]-bkgrnd;
		if(cogmask){
			sum+=im*cogmask[i];
		}else if(im>thres){
			sum+=im;
		}
	}
	block_sum_fixed(&sum, 1);
	if(tid_x()==0&&tid_y()==0){
		res[bid_x()]=sum;
	}
}
/**
   Apply thresholded CoG. One thread block per subaperture; the sums use block_sum_fixed().

   @param[out] grad Gradients. x at grad[isa] and y at grad[isa+nsa].
   @param[in] ints Subaperture images, nx*ny per subaperture.
   @param[in] scale1 Common scaling of the denominator. Used if scale2 is set.
   @param[in] scale2 If not NULL, the denominator is replaced by scale1*scale2[isa].
   @param[in] nx Number of pixels along x.
   @param[in] ny Number of pixels along y.
   @param[in] pixthetax Pixel size along x (rad).
   @param[in] pixthetay Pixel size along y (rad).
   @param[in] nsa Number of subapertures.
   @param[in] thres Pixels not exceeding thres after background subtraction are excluded.
   @param[in] bkgrnd Background to subtract from each pixel.
   @param[in] srot If not NULL, rotation angle of each subaperture (radial pixels).
*/
__global__ static void
tcog_do(Real* grad, const Real* restrict ints, Real scale1, Real* scale2, 
	int nx, int ny, Real pixthetax, Real pixthetay, int nsa, Real thres, Real bkgrnd, Real* srot){
	Real sum[3]={0, 0, 0};
	int isa=bid_x();
	ints+=isa*nx*ny;
	const Real cx=(nx-1)*0.5f;//moments about the center: replacing sum[0] by scale only scales the result.
	const Real cy=(ny-1)*0.5f;
	//loop can be replaced if block dimension matches nx, ny exactly.
	for(int iy=tid_y(); iy<ny; iy+=bdim_y()){
		for(int ix=tid_x(); ix<nx; ix+=bdim_x()){
			Real im=ints[ix+iy*nx]-bkgrnd;
			if(im>thres){
				sum[0]+=im;
				sum[1]+=im*(ix-cx);
				sum[2]+=im*(iy-cy);
			}
		}
	}
	block_sum_fixed(sum, 3);
	if(tid_x()==0&&tid_y()==0){
		if(scale2){
			Real sum2=scale1*scale2[isa];
			sum[0]=sum2; //replace intensity by constant.
		}
		if(sum[0]>thres){
			Real gx=sum[1]/sum[0]*pixthetax;
			Real gy=sum[2]/sum[0]*pixthetay;
			if(srot){
				Real s, c;
				Z(sincos)(srot[isa], &s, &c);
				Real tmp=gx*c-gy*s;
				gy=gx*s+gy*c;
				gx=tmp;
			}
			grad[isa]=gx;
			grad[isa+nsa]=gy;
		} else{
			grad[isa]=0;
			grad[isa+nsa]=0;
		}
	}
}
/**
   Zero the gradients of subapertures whose normalized area is below saat.

   @param[in,out] grad Gradients. x at grad[isa] and y at grad[isa+nsa].
   @param[in] saa Normalized subaperture area.
   @param[in] saat Threshold of the normalized area.
   @param[in] nsa Number of subapertures.
*/
__global__ static void
zero_vignetted_do(Real* grad, const Real* saa, Real saat, int nsa){
	for(int isa=bid_x()*bdim_x()+tid_x(); isa<nsa; isa+=bdim_x()*gdim_x()){
		if(saa[isa]<saat){
			grad[isa]=0;
			grad[isa+nsa]=0;
		}
	}
}

/**
   Gradients by correlation with the model image (PTYPE_CORR, peak first): the
   cross correlation of the image and i0 of a subaperture (as dcorr()), then a
   parabolic fit of the 3x3 neighborhood of the peak (as
   dparabolic_peak_3x3()). One thread block per subaperture; needs
   (2*nx-1)*(2*ny-1) Real of dynamic shared memory.

   @param[out] grad Gradients, x then y.
   @param[in] ints Images, nx*ny of each subaperture.
   @param[in] i0 Model images, nx*ny of each subaperture.
   @param[in] nx Number of pixels along x.
   @param[in] ny Number of pixels along y.
   @param[in] nsa Number of subapertures.
   @param[in] pixthetax Pixel size along x.
   @param[in] pixthetay Pixel size along y.
   @param[in] srot Angle of the radial pixels of each subaperture, or NULL.
*/
__global__ static void
corr_do(Real* grad, const Real* restrict ints, const Real* restrict i0, int nx, int ny, int nsa,
	Real pixthetax, Real pixthetay, const Real* srot){
	extern __shared__ Real corr[];
	const int isa=bid_x();
	const int ncx=2*nx-1, ncy=2*ny-1;
	const int offx2=nx-1, offy2=ny-1;
	const Real* A=ints+isa*nx*ny;
	const Real* B=i0+isa*nx*ny;
	for(int ic=tid_x(); ic<ncx*ncy; ic+=bdim_x()){
		const int offx=ic%ncx-offx2;
		const int offy=ic/ncx-offy2;
		const int sx1=offx>0?offx:0, nnx=offx>0?nx:nx+offx;
		const int sy1=offy>0?offy:0, nny=offy>0?ny:ny+offy;
		Real tmp=0;
		for(int iy1=sy1; iy1<nny; iy1++){
			for(int ix1=sx1; ix1<nnx; ix1++){
				tmp+=A[ix1+iy1*nx]*B[(ix1-offx)+(iy1-offy)*nx];
			}
		}
		corr[ic]=tmp;
	}
	__syncthreads();
	if(tid_x()==0){
		Real valmax=0;
		int jy=0, jx=0;
		for(int iy=1; iy<ncy-1; iy++){
			for(int ix=1; ix<ncx-1; ix++){
				if(corr[ix+iy*ncx]>valmax){
					jy=iy; jx=ix;
					valmax=corr[ix+iy*ncx];
				}
			}
		}
		Real gx=0, gy=0;
		if(jx&&jy){
			Real vx[3], vy[3];
			for(int iy=0; iy<3; iy++){
				vy[iy]=0; vx[iy]=0;
				for(int ix=0; ix<3; ix++){
					vy[iy]+=corr[(ix+jx-1)+(iy+jy-1)*ncx];
					vx[iy]+=corr[(iy+jx-1)+(ix+jy-1)*ncx];
				}
			}
			const Real px0=(vx[0]+vx[2])*0.5f-vx[1];
			const Real py0=(vy[0]+vy[2])*0.5f-vy[1];
			const Real px1=(vx[2]-vx[0])*0.5f;
			const Real py1=(vy[2]-vy[0])*0.5f;
			gx=px0==0?0:(-px1/(2*px0)+jx-(ncx-1)*0.5f);
			gy=py0==0?0:(-py1/(2*py0)+jy-(ncy-1)*0.5f);
			if(fabs(gx)+fabs(gy)>nx){//incorrect measurement
				gx=0; gy=0;
			}
		}
		gx*=pixthetax;
		gy*=pixthetay;
		if(srot){
			Real s, c;
			Z(sincos)(srot[isa], &s, &c);
			Real tmp=gx*c-gy*s;
			gy=gx*s+gy*c;
			gx=tmp;
		}
		grad[isa]=gx;
		grad[isa+nsa]=gy;
	}
}
/**
   Sum of the pixels of the images, selected as in CoG (cogmask, or above
   thres after removing bkgrnd; all pixels with thres=-INFINITY), in a fixed
   order: a tree reduction for each subaperture in GPU, then in double
   precision in CPU. Synchronizes the stream.
*/
static real sum_fixed(const curcell& ints, int nsa, int pixpsax, int pixpsay, const Real* cogmask, Real thres,
	Real bkgrnd, cudaStream_t stream){
	curmat res(nsa, 1);
	const dim3 cogthread(MIN(pixpsax, 32), MIN(pixpsay, 32));
	cogsum_do<<<nsa, cogthread, cogthread.x*cogthread.y*sizeof(Real), stream>>>
		(res, ints.M()(), pixpsax*pixpsay, cogmask, thres, bkgrnd);
	dmat* tmp=NULL;
	cp2cpu(&tmp, res, stream);//synchronizes the stream
	real sum=0;
	for(long i=0; i<nsa; i++) sum+=P(tmp, i);
	dfree(tmp);
	return sum;
}
/**
   Gradients from the subaperture images in GPU, as shwfs_grad(), for the
   matched filter, CoG, and correlation (with the model inputs mtche, i0sum,
   i0sumsum, cogmask, i0 set by the caller). Gradients of subapertures with saa<saat are
   zero. Asynchronous except for CoG with sigmatch=2.

   @param[out] grad Gradients, x then y, 2*nsa.
   @param[in] ints Subaperture images.
   @param[in] type Pixel processing: 0: none, PTYPE_MF: matched filter, PTYPE_COG: CoG, PTYPE_CORR: correlation with i0.
   @param[in] sigmatch Normalization: 0: by i0sum or the expected signal (siglev*saa), 1: by the intensity of
   each subaperture (matched filter: estimated by the third row of mtche), 2: by the average intensity (in the CoG) normalized by saasum (matched filter: by i0sumsum).
   @param[in] siglev Expected photons of a fully illuminated subaperture, for CoG with sigmatch=0 without i0sum.
   @param[in] cogthres CoG threshold.
   @param[in] cogoff CoG offset (background) removed.
   @param[in] saat Subapertures with saa below it are not measured.
   @param[in] saasum Sum of saa.
   @param[in] withbkgrnd 1: the images contain the residual background (bkgrnd-bkgrndc, bkgrnd2-bkgrnd2c, and rbsum, set by the
   caller), which the matched filter removes (see shwfs_grad_cfg_t.bkgrnd).
   @return 0 if done, 1 if type is not supported in GPU.
*/
int cushwfs_t::grad(curmat& grad, const curcell& ints, int type, int sigmatch, Real siglev, Real cogthres, Real cogoff,
	Real saat, Real saasum, int withbkgrnd){
	stream_t& stream=*pstream;
	const int totpix=pixpsax*pixpsay;
	switch(type){
	case 0:
		break; //no-op
	case PTYPE_MF://Matched filter
	{
		const int rb=withbkgrnd&&(bkgrnd!=bkgrndc||bkgrnd2||bkgrnd2c);
		Real sigratio=sigmatch==SIGMATCH_GLOBAL?(i0sumsum/(sum_fixed(ints, nsa, pixpsax, pixpsay, NULL, -INFINITY, 0, stream)-(rb?rbsum:0))):0;
		sa_mtche(grad, (Real(*)[3])(mtche()), ints.M(),
			sigmatch, sigratio,
			totpix, nsa, msa, rb, bkgrnd-bkgrndc, bkgrnd2?bkgrnd2():NULL, bkgrnd2c?bkgrnd2c():NULL, stream);
	}
	break;
	case PTYPE_COG:
	{//CoG
		Real scale1=0;
		Real* scale2=0;
		Real* pcogmask=cogmask();
		//the kernels loop over pixels: limit the block to 32x32 (1024) threads.
		const dim3 cogthread(MIN(pixpsax, 32), MIN(pixpsay, 32));
		switch(sigmatch){
		case 0://No signal level match. Use sum(i0) as denominator. Linear.
			if(i0sum){
				scale1=1.f;
				scale2=i0sum();
			}else{//use the expected signal level as in CPU code.
				scale1=siglev;
				scale2=saa();
			}
			break;
		case 1://Use instantaneous intensity of each sa
			break;
		case 2:{//Use averaged instantaneous intensity of pixels included in CoG.
			const real cogsum=sum_fixed(ints, nsa, pixpsax, pixpsay, pcogmask, cogthres, cogoff, stream);
			scale1=cogsum/saasum;
			scale2=saa();
		}
			break;
		default:
			error("Invalid sigmatch\n");
		}
		Real* psrot=srot?srot():NULL;
		if(pcogmask){
			wcog_do<<<nsa, cogthread, 3*cogthread.x*cogthread.y*sizeof(Real), stream>>>
			(grad, ints[0], scale1, scale2,
				pixpsax, pixpsay, pixthetax, pixthetay, nsa,
				pcogmask, cogoff, psrot);
		}else{
			tcog_do<<<nsa, cogthread, 3*cogthread.x*cogthread.y*sizeof(Real), stream>>>
			(grad, ints[0], scale1, scale2,
				pixpsax, pixpsay, pixthetax, pixthetay, nsa,
				cogthres, cogoff, psrot);
		}
	}
	break;
	case PTYPE_CORR:{//Correlation with i0, peak first
		if(!i0) error("Correlation requires i0\n");
		const int ncorr=(2*pixpsax-1)*(2*pixpsay-1);
		corr_do<<<nsa, MIN(ncorr, 256), ncorr*sizeof(Real), stream>>>
			(grad, ints.M()(), i0(), pixpsax, pixpsay, nsa, pixthetax, pixthetay, srot?srot():NULL);
	}
	break;
	default:
		return 1;
	}
	if((type==PTYPE_MF||type==PTYPE_COG||type==PTYPE_CORR)&&saat>0){
		//vignetted subapertures are not measured (as in the CPU version shwfs_grad)
		zero_vignetted_do<<<DIM(nsa, 256), 0, stream>>>
			(grad, saa(), saat, nsa);
	}
	CUDA_CHECK_ERROR;
	return 0;
}

/**
   Partial z-tilt sums of the OPD: block (isa, iby) adds amp*opd, and its x and
   y moments, over rows iby*nrow to (iby+1)*nrow-1 of subaperture isa into
   part[(isa*3+k)*nby+iby], k=0,1,2.

   @param[out] part Partial sums, 3*nby per subaperture.
   @param[in] opd OPD of all subapertures, nx*nx per subaperture.
   @param[in] dx Sampling of OPD (m).
   @param[in] nx Number of OPD points along each side of a subaperture.
   @param[in] nrow Number of rows per block.
   @param[in] orig Origin (lower left corner) of each subaperture.
   @param[in] amp Amplitude, same layout as opd.
*/
static __global__ void
cuztilt_part_do(Acc* restrict part, const Real* restrict opd, const Real dx, const int nx, const int nrow,
	const Real(*orig)[2], const Real* restrict amp){
	extern __shared__ Acc a0[];
	const int nth=bdim_x()*bdim_y();
	const int idx=tid_x()+tid_y()*bdim_x();
	Acc* a[3];
	for(int i=0; i<3; i++){
		a[i]=a0+nth*i;
	}
	Acc as[3]={0,0,0};//accumulate in registers
	const int isa=bid_x();
	const int iby=bid_y();
	const int nby=gdim_y();
	const int skip=isa*nx*nx;
	const Real ox=orig[isa][0];
	const Real oy=orig[isa][1];
	const int iy1=min(nx, (iby+1)*nrow);
	for(int iy=iby*nrow+tid_y(); iy<iy1; iy+=bdim_y()){
		const int skip2=skip+iy*nx;
		const Real y=iy*dx+oy;
		for(int ix=tid_x(); ix<nx; ix+=bdim_x()){
			const int ind=skip2+ix;
			const Real tmp=amp[ind]*opd[ind];
			as[0]+=tmp;
			as[1]+=tmp*(dx*ix+ox);
			as[2]+=tmp*y;
		}
	}
	for(int i=0; i<3; i++){
		a[i][idx]=as[i];
	}
	for(int step=nth>>1;step>0;step>>=1){
		__syncthreads();
		if(idx<step){
			for(int i=0; i<3; i++){
				a[i][idx]+=a[i][idx+step];
			}
		}
	}
	if(idx<3){
		part[(isa*3+idx)*nby+iby]=a[idx][0];
	}
}
/**
   Add the partial sums of cuztilt_part_do() in a fixed order and add alpha
   times the z-tilt gradients to g. Block isa, of 32x3 threads, handles
   subaperture isa: thread (t, k) adds the partial sums t, t+32, ... of moment k,
   and the 32 are then added as a tree.

   @param[in,out] g Gradients, x then y, accumulated into.
   @param[in] part Partial sums, 3*nby per subaperture.
   @param[in] nby Number of partial sums of each moment.
   @param[in] nsa Number of subapertures.
   @param[in] imcc Inverse of piston/tip/tilt mode covariance, 3x3 per subaperture.
   @param[in] alpha Scaling factor.
*/
static __global__ void
cuztilt_add_do(Real* restrict g, const Acc* restrict part, const int nby, const int nsa, const Real* imcc, Real alpha){
	__shared__ Acc a[3][32];
	const int isa=bid_x();
	const int it=tid_x();
	const int k=tid_y();
	const Acc* p=part+(isa*3+k)*nby;
	Acc sum=0;
	for(int i=it; i<nby; i+=32) sum+=p[i];
	a[k][it]=sum;
	for(int step=16; step>0; step>>=1){
		__syncthreads();
		if(it<step) a[k][it]+=a[k][it+step];
	}
	__syncthreads();
	if(k==0&&it<2){
		const Real(*restrict A)[3]=(const Real(*)[3])(imcc+isa*9);
		g[isa+it*nsa]+=alpha*(Real)(a[0][0]*A[0][it+1]+a[1][0]*A[1][it+1]+a[2][0]*A[2][it+1]);
	}
}

/**
   Compute z-tilt gradients over each of the nsa square subapertures of nx*nx
   points and add alpha times the result to g. A subaperture is split into row
   blocks when there are few subapertures, so that the GPU is filled; the
   partial sums are added in a fixed order, so the result is reproducible.

   @param[in,out] g Gradients, x then y, accumulated into.
   @param[in] opd OPD of all subapertures, nx*nx per subaperture.
   @param[in] nsa Number of subapertures.
   @param[in] dx Sampling of OPD (m).
   @param[in] nx Number of OPD points along each side of a subaperture.
   @param[in] imcc Inverse of piston/tip/tilt mode covariance, 3x3 per subaperture.
   @param[in] orig Origin (lower left corner) of each subaperture.
   @param[in] amp Amplitude, same layout as opd.
   @param[in] alpha Scaling factor.
   @param[in] stream CUDA stream.
   @param[in,out] buf Persistent memory for the partial sums, or NULL to allocate.
*/
void cuztilt(Real* restrict g, Real* restrict opd, const int nsa, const Real dx, const int nx, Real* imcc,
	const Real(*orig)[2], const Real* restrict amp, Real alpha, cudaStream_t stream, cupart_t* buf){
	const dim3 nth(32, 8);
	//row blocks per subaperture: about 256 blocks in all, at least 8 rows each
	int nby=MAX(1, MIN((256+nsa-1)/nsa, (nx+7)/8));
	const int nrow=(nx+nby-1)/nby;
	nby=(nx+nrow-1)/nrow;
	Acc* part=reduce_part_get(buf, (long)nsa*3*nby, stream);
	cuztilt_part_do<<<dim3(nsa, nby), nth, nth.x*nth.y*3*sizeof(Acc), stream>>>
		(part, opd, dx, nx, nrow, orig, amp);
	cuztilt_add_do<<<nsa, dim3(32, 3), 0, stream>>>(g, part, nby, nsa, imcc, alpha);
	if(!buf) reduce_part_free(part, stream);
}

/**
   Apply field stop to the OPD: propagate to the focal plane, multiply by the
   field stop mask, propagate back, and replace opd by the unwrapped phase.

   @param[in,out] opd OPD, replaced by the field stop filtered OPD.
   @param[in] amp Amplitude.
   @param[in] embed Index of OPD points in the nembed*nembed FFT grid.
   @param[in] nembed Size of the FFT grid.
   @param[in] fieldstop Field stop mask in the focal plane.
   @param[in] wvl Wavelength (m).
   @param[in] fftplan FFT plan for nembed*nembed.
   @param[in] stream CUDA stream.
*/
void
cu_fieldstop(curmat& opd, curmat& amp, int* embed, int nembed,
	curmat& fieldstop, Real wvl, cuplan_t fftplan, cudaStream_t stream){
	cucmat wvf(nembed, nembed);
	embed_wvf_do<<<DIM(opd.Nx(), 256), 0, stream>>>(wvf, opd, amp, embed, opd.Nx(), wvl);
	CUFFT(fftplan, wvf, CUFFT_FORWARD);
	cwm_do<<<DIM(wvf.N(), 256), 0, stream>>>(wvf(), fieldstop(), wvf.N());
	CUFFT(fftplan, wvf, CUFFT_INVERSE);
	unwrap_phase_do<<<DIM(opd.Nx(), 256), 0, stream>>>(wvf, opd, embed, opd.Nx(), wvl);
}
