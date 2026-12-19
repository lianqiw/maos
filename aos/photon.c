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
#include "photon.h"
/**
   \file photon.c
   Photon flux of a star and the sky background in a subaperture from the magnitude.
*/
/**
   Compute the number of photons of a star in a subaperture from its magnitude,
   the background per pixel, and the SNR and NEA of a quadcell. The atmosphere
   absorbs 2% per airmass, and the background scales with the airmass.

   @param[out] pNp Number of signal photons at each wavelength (nwvl). Allocated if NULL. May be NULL to skip.
   @param[out] Nptot Total number of signal photons (sum of Np). May be NULL.
   @param[out] Nbtot Number of background photons per pixel. May be NULL.
   @param[out] QCSNR Signal to noise ratio of a quadcell. May be NULL.
   @param[out] QCNEA Noise equivalent angle (radian) of a quadcell with Nyquist sampling. May be NULL.
   @param[in] cfg The star, the subaperture, and the bands.
*/
void photon_flux(dmat **pNp, real *Nptot, real *Nbtot, real *QCSNR, real *QCNEA, const photon_flux_cfg_t *cfg){
	if(!cfg||!cfg->zb||!cfg->wvl||!cfg->mag||!(cfg->dxsa>0)||!(cfg->dt>0)){
		error("Invalid input: zb, wvl, mag, dxsa, and dt are required.\n");
		return;
	}
	const photon_zb_t *zb=cfg->zb;
	const int nwvl=PN(cfg->wvl);
	if(PN(cfg->mag)<nwvl||(cfg->strehl&&PN(cfg->strehl)<nwvl)){
		error("mag (and strehl) should have %d elements.\n", nwvl);
		return;
	}
	const real dxsa=cfg->dxsa;
	const real dt=cfg->dt;
	const real za=cfg->za;
	real pixas=cfg->pixtheta*RAD2AS;/*in arcsec. */
	real Npsum=0;
	real Nbsum=0;
	real saa;
	dmat *Np=NULL;
	if(pNp){
		if(!*pNp){
			*pNp=dnew(nwvl, 1);
		}else if(PN(*pNp)!=nwvl){
			error("Np has %ld elements, expect %d.\n", PN(*pNp), nwvl);
		}
		Np=*pNp;
	}
	real Nptmp[nwvl];
	if(cfg->iscircle){
		saa=M_PI*pow(dxsa*0.5, 2);
	} else{
		saa=pow(dxsa, 2);
	}
	real Npwvl=0;
	for(int iwvl=0; iwvl<nwvl; iwvl++){
		real wvl=P(cfg->wvl, iwvl);
		real imperr_rad2=pow(cfg->imperrnm*1e-9*(2*M_PI/wvl), 2);
		real imperr_strehl=exp(-imperr_rad2);

		int jwvl;
		for(jwvl=0; jwvl<NX(zb->wvl); jwvl++){
			if(fabs(wvl-P(zb->wvl, jwvl))<0.1e-6){
				break;
			}
		}
		if(jwvl==NX(zb->wvl)){
			error("wvl=%g is not configured\n", wvl);
			continue;
		}
		real Z=P(zb->Z, jwvl);
		real ZB=pow(10, -P(zb->B, jwvl)/2.5)*Z;
		real thruputqe=P(zb->thruput, jwvl)*P(zb->qe, jwvl);
		real excessbkgrnd=P(zb->excessbkgrnd, jwvl);

		real absorp=(1./cos(za)-1)*(-log(0.98));/*atmosphere absorption. */
		real strehl_iwvl=1;
		if(cfg->strehl){
			strehl_iwvl=P(cfg->strehl, iwvl);
		}
		Nptmp[iwvl]=dt*saa*pow(10, -(absorp+P(cfg->mag, iwvl))/2.5)*Z*thruputqe*strehl_iwvl*imperr_strehl;
		if(Np) P(Np, iwvl)=Nptmp[iwvl];
		Npsum+=Nptmp[iwvl];
		Nbsum+=dt*saa*pow(pixas, 2)*ZB*thruputqe*(1.+excessbkgrnd)/cos(za);//background scale with sec(za). 2012-10-31.
		Npwvl+=Nptmp[iwvl]/wvl;
	}
	real wvlm=Npsum/Npwvl; /*Average wavelength 1/mean(1/wvl) with signal weighting */
	real deltheta=wvlm/dxsa;
	real thetaB=3.*M_PI*deltheta/16.;
	real snr=Npsum/sqrt(Npsum+4*Nbsum+4.*pow(cfg->rne, 2));
	if(Nptot) *Nptot=Npsum;
	if(Nbtot) *Nbtot=Nbsum;
	if(QCSNR) *QCSNR=snr;
	if(QCNEA) *QCNEA=thetaB/snr;
}
