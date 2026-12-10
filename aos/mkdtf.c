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
#include "mkdtf.h"
#include "mkh.h"
#include "libmisc.h"
/**
   Create a chess pattern on nominal that absorbes fftshift
   fft[nominal*otf(peak in corner)] gives psf in center.

   @param[in,out] wvf The OTF with peak in center, modified in place.
*/
void cotf_treat(cmat *wvf){
	cfftshift(wvf);//peak in corner
	cfft2(wvf, -1);//peak in corner
	cfftshift(wvf);//peak in center
	cfft2(wvf, 1);//peak in corner with chess pattern. fft again will bring peak to center
	cscale(wvf, 1./(real)(NX(wvf)*NY(wvf)));//cancel FFT scaling effect.
}
/**
   Real valued version of cotf_treat().

   @param[in,out] otf The OTF with peak in center, modified in place.
*/
void dotf_treat(dmat *otf){
	cmat *wvf=NULL;
	ccp_real(&wvf, otf);
	cotf_treat(wvf);
	creal_to(&otf, 0, wvf, 1);
	cfree(wvf);
}
/**
   Create a OTF for pix blur and pixel binning effect

   @param[out] nominal The result. Allocated or resized as needed.
   @param[in] notfx Size of FFT along x.
   @param[in] notfy Size of FFT along y.
   @param[in] pdthetax Ratio of pixel size vs PSF sampling along x. 0 to disable pixel binning.
   @param[in] pdthetay Ratio of pixel size vs PSF sampling along y.
   @param[in] pixrot Rotation of pixel array against PSF (radian, polar coordinate).
   @param[in] pixblur Pixel blur sigma (fraction of pixel).
   @param[in] treat 1: embed a FFT shift in nominal with dotf_treat(). 2: apply dfftshift. 0: none.
*/
void dtf_otf(dmat **nominal, long notfx, long notfy, real pdthetax, real pdthetay, real pixrot, real pixblur, int treat){
	const long notfx2=notfx>>1;
	const long notfy2=notfy>>1;
	real ct=pixrot!=0?cos(pixrot):1;
	real st=pixrot!=0?sin(pixrot):0;
	real duxp=pdthetax/notfx;
	real duyp=pdthetay/notfy;
	pixblur=fabs(pixblur);
	real bxp2=-2*pow(M_PI*pixblur*duxp, 2);
	real byp2=-2*pow(M_PI*pixblur*duyp, 2);
	dinit(nominal, notfx, notfy);
	for(long iy=0; iy<notfy; iy++){
		long jy=iy-notfy2;
		for(long ix=0; ix<notfx; ix++){
			long jx=ix-notfx2;
			real ir=ct*jx+st*jy;
			real ia=-st*jx+ct*jy;
			//Pixel function
			P(*nominal, ix, iy)=(pdthetax?sinc(ir*duxp)*sinc(ia*duyp)*pdthetax*pdthetay:1)*(pixblur?exp(bxp2*(ir*ir)+byp2*(ia*ia)):1);
			/*if(ix==0 && iy==0){
				info("%g, %g, %g, %g\n", (ir*duxp), (ia*duyp), bxp2*(ir*ir), byp2*(ia*ia));
			}*/
		}
	}
	if(treat==1){
		dotf_treat(*nominal);
	}else if(treat==2){
		dfftshift(*nominal);
	}
}

/**
   mkdtf() computes the parameters used to sample PSFs onto detectors in the
   Fourier domain. It incorporates size of the detector pixels, and charge
   diffusion. For polar coordinate detectors, it also rotates the pixels and
   pixel coordinates so that they are aranged along the radial and azimuthal
   direction.

   @param[in] wvls List of wavelength (m).
   @param[in] dxsa Subaperture size (m).
   @param[in] embfac Embedding factor (2).
   @param[in] notfx FFT size along x.
   @param[in] notfy FFT size along y.
   @param[in] pixpsax Number of pixels along x(r).
   @param[in] pixpsay Number of pixels along y(a).
   @param[in] pixthetax Pixel size along x (r) (radian).
   @param[in] pixthetay Pixel size along y (a) (radian).
   @param[in] pixoffx Offset of image center from center of pixel array, along x or radial, in unit of pixel. Can be NULL.
   @param[in] pixoffy Offset of image center from center of pixel array, along y or azimuthal, in unit of pixel. Can be NULL.
   @param[in] pixblur Pixel blur sigma (fraction of pixel).
   @param[in] pixrot Rotation angle of pixels islands in each subaperture. For polar coordinate only. Can be NULL.
   @return Newly allocated array of nwvl dtf_t; free with dtf_free().
*/
dtf_t* mkdtf(const dmat* wvls, real dxsa, real embfac, long notfx, long notfy, long pixpsax, long pixpsay,
	real pixthetax, real pixthetay, const dmat* pixoffx, const dmat* pixoffy, const real pixblur, const dcell* pixrot){
	int nwvl=(int)(NX(wvls)*NY(wvls));
	dtf_t* dtfs=mycalloc(nwvl, dtf_t);
	dtfs->nwvl=nwvl;
	//const real blurx=pixblur*pixthetax;
	//const real blury=pixblur*pixthetay;
	//const real e0x=-2*M_PI*M_PI*blurx*blurx;//blurring factors
	//const real e0y=-2*M_PI*M_PI*blury*blury;
	//const int do_blur=fabs(blurx)>EPS&&fabs(blury)>EPS;
	const long notfx2=notfx>>1;
	const long notfy2=notfy>>1;
	const real pxo=-(pixpsax*0.5-0.5)*pixthetax;
	const real pyo=-(pixpsay*0.5-0.5)*pixthetay;
	
	const int nwfs=(int)MAX(pixoffx?NY(pixoffx):1, pixrot?NX(pixrot):1);
	const long nsa=MAX(pixoffx?NX(pixoffx):1, pixrot?NX(P(pixrot, 0)):1);

	/*both nominal and si depends on wavelength.*/
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		const real wvl=P(wvls,iwvl);
		const real dtheta=wvl/(dxsa*embfac);/*PSF sampling. */
		const real dux=1./(dtheta*notfx);
		const real duy=1./(dtheta*notfy);
		/*For LGS WFS (srot!=NULL), there is elongation effect. For radial pixel
		  CCD without using rotating psf/otf method, we need to create
		  nominal/si for each subaperture. The PSF/OTF and hence DTF are on x/y
		  coordinate, so pixels and pixel coordinates need to rotated to r/a
		  direction. When DTF is along x/y coord, pixel is r/a coord, or when
		  there is pixoffx, we also need multiple DTFs.
		*/
		dtfs[iwvl].dtheta=dtheta;
		dtfs[iwvl].dxsa=dxsa;
		dtfs[iwvl].radpix=pixrot?1:0;
		dtfs[iwvl].wvl=wvl;
		dtfs[iwvl].notfx=notfx;
		dtfs[iwvl].notfy=notfy;
		dtfs[iwvl].pixpsax=pixpsax;
		dtfs[iwvl].pixpsay=pixpsay;
		dtfs[iwvl].pixthetax=pixthetax;
		dtfs[iwvl].pixthetay=pixthetay;
		dtfs[iwvl].nominal=dcellnew_same(nsa, nwfs, notfx, notfy);
		dtfs[iwvl].si=dspcellnew(nsa, nwfs);
		dcell* nominals=dtfs[iwvl].nominal;
		dspcell* sis=dtfs[iwvl].si;
		//Coordinate of PSF points
		loc_t* loc_psf=mksqloc(notfx, notfy, dtheta, dtheta, -notfx2*dtheta, -notfy2*dtheta);
		real theta=0;
		//real ct=1;
		//real st=0;
		for(int iwfs=0; iwfs<nwfs; iwfs++){
			for(long isa=0; isa<nsa; isa++){
				if(pixrot){
					theta=P(PR(pixrot,iwfs,0),isa);
				}
				dtf_otf(&P(nominals, isa, iwfs), notfx, notfy, pixthetax/dtheta, pixthetay/dtheta, theta, pixblur, 1);
				//Coordinate of pixels
				real dx=pixoffx?(PR(pixoffx, isa, iwfs)*pixthetax):0;
				real dy=pixoffy?(PR(pixoffy, isa, iwfs)*pixthetay):0;
				loc_t* loc_ccd=mksqloc(pixpsax, pixpsay, pixthetax, pixthetay, pxo-dx, pyo-dy);
				P(sis, isa, iwfs)=mkh(ADDR((propdata_t){.locin=loc_psf, .locout=loc_ccd, .rot=-theta}));
				locfree(loc_ccd);
			}/*isa */
		}/*iwfs */
		locfree(loc_psf);

		dtfs[iwvl].Ux=cnew(notfx, 1);
		dtfs[iwvl].Uy=cnew(notfy, 1);
		comp* Ux=P(dtfs[iwvl].Ux);
		comp* Uy=P(dtfs[iwvl].Uy);

		/*The following is used in genseotf to compute shifted i0.*/
		for(long ix=0; ix<notfx; ix++){
			long jx=ix<notfx2?ix:(ix-notfx);
			Ux[ix]=COMPLEX(0, -2.*M_PI*jx*dux);
		}
		for(long iy=0; iy<notfy; iy++){
			long jy=iy<notfy2?iy:(iy-notfy);
			Uy[iy]=COMPLEX(0, -2.*M_PI*jy*duy);
		}

	}/*iwvl */
	return dtfs;
}

/**
   Compute the elongation transfer function (ETF) for LGS WFS subapertures from
   the sodium profile. The DTF nominal is fused into the ETF.

   A sodium atom at range h is seen by a subaperture at distance rsa from the
   LLT at radial angle theta=rsa/h-rsa/hs. With no_interp, the ETF is the
   direct sum ETF(k)=sum_j P(h_j)exp(-2*pi*i*k_r*theta_j) over the profile
   points, with k_r the radial component of the spatial frequency k. Otherwise
   the profile is interpolated onto a uniform 1-d radial angle grid (2x over
   sampled and 2x padded), normalized to sum to the profile sum (i0scale),
   Fourier transformed, and the 1-d ETF is interpolated onto the 2-d frequency
   grid along the radial direction srot.

   @param[in] dtfs The dtfs, one per wavelength.
   @param[in] sodium_ The sodium profile. In each cell first column is coordinate (m). Different cells must have the same coordinate. Can also be a dmat.
   @param[in] icol Which sodium profile column to use (wrapped).
   @param[in] srot Rotation angle of each subaperture (radian). Required.
   @param[in] srsa Subaperture to LLT distance (m).
   @param[in] hs LGS WFS focus altitude (m).
   @param[in] htel Telescope altitude (m).
   @param[in] za_rad Zenith angle (radian).
   @param[in] no_interp Use direct sum instead of interpolation + FFT. Slower.
   @return Newly allocated array of nwvl etf_t; free with etf_free().
*/
etf_t* mketf(const dtf_t* dtfs, const_anyarray sodium_, int icol, const dcell* srot, const dcell* srsa,
	real hs, real htel, real za_rad, int no_interp){
	if(!srot){
		error("srot is required\n");
		return NULL;
	}
	int nwvl=dtfs[0].nwvl;
	etf_t* etfs=mycalloc(nwvl, etf_t);
	etfs->nwvl=nwvl;
	etfs->hs=hs;
	/*setup elongation along radial direction. don't care azimuthal. */
	const cell *sodium=sodium_.c;
	const int nllt=(int)MAX(NX(srot), iscell(sodium)?NX(sodium):1);
	const long nsa=P(srot,0)->nx;
	dmat* sodium0=dmat_cast(iscell(sodium)?P(sodium,0):sodium);
	const int ncol=(int)(sodium0->ny-1);
	const long nhp=NX(sodium0);
	const real* px=P(sodium0);
	const real cosza=cos(za_rad);
	const long icolwrap=wrap_seq(icol, ncol);
	//info("Na using column %d.\n",icol);

	//adjusting sodium height for the zenith angle;
	real hpmin=0, dhp1=0;
	if(nhp==1){
		no_interp=1;
	}
	if(!no_interp){/**Requires linear spacing*/
		hpmin=(px[0]-htel)/cosza;
		dhp1=cosza/(px[1]-px[0]);
		/*assume linear spacing. check the assumption valid */
		real diff;
		if((diff=fabs((px[nhp-1]-px[0])/((nhp-1)*(px[1]-px[0]))-1.))>1.e-3){
			error("The sodium profile is not evenly spaced. The variation is %g%%\n", diff*100);
		}
	}//else: Any spacing is ok.

	/*the sum of pp determines the scaling of the pixel intensity. */
	real* pna[nllt];
	real i0scale[nllt];
	for(int illt=0; illt<nllt; illt++){
		dmat* sodiumi=dmat_cast(iscell(sodium)?PR(sodium, illt, 0):sodium);
		pna[illt]=PCOL(sodiumi, 1+icolwrap);
		i0scale[illt]=dvecsum(pna[illt], nhp);
		if(fabs(i0scale[illt]-1)>0.01){
			warning("Siglev is scaled by %g by sodium profile\n", i0scale[illt]);
		}
	}
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		const real dtheta=dtfs[iwvl].dtheta;
		const long notfx=dtfs[iwvl].notfx;
		const long notfy=dtfs[iwvl].notfy;
		const long notfx2=notfx>>1;
		const long notfy2=notfy>>1;
		const real dux=1./(dtheta*notfx);
		const real duy=1./(dtheta*notfy);
		
		/*
		  PSF/OTF/ETF is defined in x/y coordinate.
		  2010-01-04: Fuse dtf nominal into etf for this case.
		*/
		ccell* petf=etfs[iwvl].etf=ccellnew_same(nsa, nllt, notfx, notfy);

		etfs[iwvl].icol=icol;
		if(no_interp){ /* No interpolation, no fft. intensity scaling is automatically taken care of */
			OMP_FOR_COLLAPSE(2, NTHREAD)
			for(int illt=0; illt<nllt; illt++){
				for(long isa=0; isa<nsa; isa++){
					const real rsa=P(P(srsa,illt),isa);
					const real theta=P(PR(srot, illt, 0), isa);
					const real ct=cos(theta);
					const real st=sin(theta);
					cmat* etf2d=P(petf, isa, illt);
					for(int icompy=0; icompy<notfy; icompy++){
						const real ky=duy*(icompy>=notfy2?(icompy-notfy):icompy);
						for(int icompx=0; icompx<notfx; icompx++){
							const real kx=dux*(icompx>=notfx2?(icompx-notfx):icompx);
							const real kr=(ct*kx+st*ky);/*along radial*/
							for(long ih=0; ih<nhp; ih++){
								if(pna[illt][ih]>0){
									const real tmp=(-TWOPI*(kr*(rsa*cosza/(px[ih]-htel)-rsa/hs)));
									P(etf2d, icompx, icompy)+=pna[illt][ih]*EXPI(tmp);
								}
							}
						}
					}
				}//isa
			}//illt
		} else{
			/*
			  The ETF is computed as DFT
			  ETF(k_i)=\sum_j exp(-2*\pi*I*k_i*{\theta}_j)P({\theta}_j)
			  Where \theta_j is the radial coord of pixel j, and
			  P({\theta}_j}=sodium(h_j) with h_j=rsa*hs/(rsa+hs*{\theta}_j)
			  where hs is GS distance and rsa is subaperture to LLT distance
			  We replace the above interpolation (and FFT) by doing summation directly
			  ETF(k_i)=\sum_j exp(-2*\pi*I*k_i*(rsa/h_j-rsa/hs))P(h_j)
			*/
			const int npad=2;/*zero padding to reduce aliasing */
			const int nover=2;/*enough size for rotation*/
			const long netf=notfx*nover*npad;
			const real dtetf=dtheta/nover;
			const real dusc=(netf*dtetf)/(dtheta*notfx);
			dmat* thetas=dnew(netf, 1);
			const long netf2=netf>>1;
			/*Only interpolating the center part. the rest is padding. */
			const long etf0=netf2-(long)round(notfx2*(dtheta/dtetf));
			const long etf1=etf0+(long)round(notfx*(dtheta/dtetf));
			if(etf0<0) error("Invalid configuration\n");
			for(long it=etf0; it<etf1; it++){
				P(thetas,it)=(it-netf2)*dtetf;
			}
			int ncrop=0;
			real max_crop=0;
			ccell *etf_cache=ccellnew_same(MAXTHREAD,1,netf, 1);
			OMP_FOR_COLLAPSE(2, NTHREAD)
			for(int illt=0; illt<nllt; illt++){
				for(long isa=0; isa<nsa; isa++){
					/*1d ETF along radius. */
					int ithread=0;
#ifdef _OPENMP
					ithread=omp_get_thread_num();
#endif		
					cmat *etf=P(etf_cache, ithread);
					real rsa=P(P(srsa,illt),isa);
					real etf2sum=0;
					if(!rsa){
						cset(P(petf, isa, illt), 1);
					}else{
						czero(etf);
						for(long icomp=etf0; icomp<etf1; icomp++){
							/*peak in center */
							const real itheta=P(thetas,icomp);
							/*non linear mapping. changed from - to + on 2014-05-07.*/
							const real ih=hs*rsa/(rsa+itheta*hs);
							/*interpolating to get Na profile strenght. */
							/*this is bilinear interpolation. not good. need to do averaging */
							const real iih=(ih-hpmin)*dhp1;
							const int iihf=ifloor(iih);
							const real iihw=iih-iihf;
							if(iihf<0||iihf>nhp-2){
								P(etf,icomp)=0.;
							} else{
								real tmp=pna[illt][iihf]*(1.-iihw)+pna[illt][iihf+1]*iihw;
								/*neglected rsa1 due to renormalization. */
								P(etf,icomp)=tmp;
								etf2sum+=tmp;
							}
						}
					}
					if(etf2sum){
						/*
							Changed: We normalize the etf by sum(profile), so we can model
							the variation of the intensity and meteor trails.
						*/
						cscale(etf, i0scale[illt]/etf2sum);

						//check for truncation
						const real ratio_edge=0.5*creal(P(etf,etf0)+P(etf,etf1-1))/creal(P(etf,netf2));
						if(ratio_edge>0.1){
							OMP_CRITICAL
							{
								ncrop++;
								if(ratio_edge>max_crop) max_crop=ratio_edge;
							}
						}
							
						cfftshift(etf);/*put peak in corner; */
						cfft2(etf, -1);

						/*Rotate the ETF. */
						/*need to put peak in center. */
						cfftshift(etf);
						const real theta=P(PR(srot, illt, 0), isa);
						real ct=cos(theta);
						real st=sin(theta);
						cmat* etf2d=P(petf, isa, illt);
						for(int icompy=0; icompy<notfy; icompy++){
							real iy=(icompy-notfy2);
							for(int icompx=0; icompx<notfx; icompx++){
								real ix=(icompx-notfx2);
								real ir=(dusc*(ct*ix+st*iy))+netf2;/*index in etf */
								int iir=ifloor(ir);
								ir=ir-iir;
								if(iir>=0&&iir<netf-1){
									/*bilinear interpolation. */
									P(etf2d, icompx, icompy)=P(etf,iir)*(1.-ir)+P(etf,iir+1)*ir;
								}/*else{P(etf2d,icompx,icompy)=0;}*/
							}
						}
						cfftshift(P(petf, isa, illt));/*peak in corner; */
					}
				}//for isa
			}//for illt.
			ccellfree(etf_cache);
			dfree(thetas);
			if(ncrop){
				warning("Sodium profile is cropped by up to %.2f%% for %d subaps. Increase powfs.pixpsa or powfs.notf.\n", max_crop*100, ncrop);
			}
		}//if na_interp else
		//fuse nominal to etf to avoid multiply again.
		for(int illt=0; illt<nllt; illt++){
			for(long isa=0; isa<nsa; isa++){
				ccwmd(P(petf, isa, illt), PR(dtfs[iwvl].nominal, isa, illt));
			}
		}
	}//for iwvl
	return etfs;
}

/**
   Free the array of dtf_t (one per wavelength). Use the dtf_free() macro.

   @param[in] dtfs The array to free. Can be NULL.
*/
void dtf_free_do(dtf_t* dtfs){
	if(!dtfs) return;
	for(int iwvl=0;iwvl<dtfs->nwvl;iwvl++){
		ccellfree(dtfs[iwvl].nominal);
		dspcellfree(dtfs[iwvl].si);
		cfree(dtfs[iwvl].Ux);
		cfree(dtfs[iwvl].Uy);
	}
	free(dtfs);
}

/**
   Free the array of etf_t (one per wavelength). Use the etf_free() macro.

   @param[in] etfs The array to free. Can be NULL.
*/
void etf_free_do(etf_t* etfs){
	if(!etfs) return;
	for(int iwvl=0;iwvl<etfs->nwvl;iwvl++){
		ccellfree(etfs[iwvl].etf);
	}
	free(etfs);
}
/**
   profile is nxm array with m>=2. First column is coordinate and the remaining
   is function of coordinate. This routine smoothes the profile on new
   coordinate with spacing of dxnew.

   @param[in] prof The profile.
   @param[in] dxnew The new coordinate spacing.
   @return Newly allocated smoothed profile, or a reference to prof if no smoothing is needed. The caller frees it.
*/
dmat* sodium_smooth(const dmat* prof, real dxnew){
	const long nxin=NX(prof);
	const real x0in=P(prof,0);
	const real dxin=(P(prof,nxin-1)-x0in)/(nxin-1);
	dmat* out;
	if(dxnew>dxin*2){
		dbg("Smoothing sodium profile from %g to %g m sampling\n", dxin, dxnew);
		const long nxnew=ceil((P(prof,nxin-1)-x0in)/dxnew);
		loc_t* loc_in=mk1dloc_vec(P(prof), nxin);
		loc_t* loc_out=mk1dloc(x0in, dxnew, nxnew);
		dsp* ht=mkht(ADDR((propdata_t){.locin=loc_out, .locout=loc_in}));
		out=dnew(nxnew, NY(prof));
		memcpy(P(out), loc_out->locx, sizeof(real)*nxnew);
		for(long icol=1; icol<NY(prof); icol++){
			dmat pin={0}, pout={0};//temporary, does not own reference, no need to free
			dcols(&pin, prof, icol, 1);/*input profile */
			dcols(&pout, out, icol, 1);/*output profile */
			dspmv(&pout, ht, &pin, 'n', 1);
			real Nasum=dvecsum(PCOL(prof, icol), nxin);/*preserve sum of input profile */
			dvecnormalize_sumabs(PCOL(out, icol), nxnew, Nasum);
		}
		dspfree(ht);
		locfree(loc_in);
		locfree(loc_out);
	} else{
		dbg("Not smoothing sodium profile from %g to %g\n", dxin, dxnew);
		out=dref(prof);
	}
	return out;
}
/**
   Apply sodium_smooth() to each sodium profile in profs.

   @param[in] profs The profiles.
   @param[in] dxnew The new coordinate spacing.
   @return Newly allocated dcell; the caller frees it.
*/
dcell *sodium_smooth_cell(const dcell *profs, real dxnew){
	dcell *out=dcellnew(NX(profs), NY(profs));
	for(int ix=0; ix<PN(profs); ix++){
		P(out,ix)=sodium_smooth(P(profs, ix), dxnew);
	}
	return out;
}
