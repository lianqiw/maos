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
#include "beam.h"

/**
   Make a beam launched through a circular aperture of diameter d. The grid is
   one square subaperture of sampling dx, at least max(d, dmin) wide, centered
   on the aperture. Use dmin to match the size of a subaperture that the beam
   is imaged with, so that the OTFs have the same sampling. Set the amplitude
   with beam_set_amp() before using it.

   @param[in] d Diameter of the aperture (m).
   @param[in] dmin Minimum width of the grid (m).
   @param[in] dx Sampling of the grid (m).
   @return The beam. Free with beam_free().
*/
beam_t *beam_new(real d, real dmin, real dx){
	if(!(d>0)||!(dx>0)){
		error("d=%g and dx=%g should be positive.\n", d, dx);
	}
	beam_t *beam=mycalloc(1, beam_t);
	beam->d=d;
	real width=MAX(d, dmin);
	int nx=round(width/dx); width=dx*nx;
	beam->pts=ptsnew(1, width, width, nx, nx, dx, dx);
	beam->pts->origx[0]=(dx-width)*0.5;
	beam->pts->origy[0]=(dx-width)*0.5;
	beam->loc=mksqloc(nx, nx, dx, dx, beam->pts->origx[0], beam->pts->origy[0]);
	return beam;
}
/**
   Set the amplitude of the beam (copied) and the weighted tip/tilt it implies.

   @param[in,out] beam The beam.
   @param[in] amp The amplitude on beam->loc, nonnegative.
*/
void beam_set_amp(beam_t *beam, const dmat *amp){
	if(!amp||PN(amp)!=beam->loc->nloc){
		error("amp should have %ld points.\n", beam->loc->nloc);
	}
	if(dmin(amp)<0){
		error("amp should not be negative (put the sign in the OPD as half a wavelength).\n");
	}
	dcp(&beam->amp, amp);
	cellfree(beam->mcc);
	cellfree(beam->imcc);
	beam->mcc=pts_mcc_ptt(beam->pts, P(beam->amp));
	beam->imcc=dcellinvspd_each(beam->mcc);
}
/**
   Make the amplitude of a Gaussian beam on the grid of the beam, clipped by the
   aperture. The beam may be decentered from the aperture, which clips it more.
   The amplitude is normalized so that the OTF of the unclipped beam peaks at 1.

   @param[in] beam The beam (beam_new()).
   @param[in] waist Radius (m) where the amplitude drops to 1/e (the intensity to 1/e^2).
   @param[in] ox Decenter of the beam from the aperture along x (m).
   @param[in] oy Decenter of the beam from the aperture along y (m).
   @return Amplitude on beam->loc. Newly allocated.
*/
dmat *beam_amp_gauss(const beam_t *beam, real waist, real ox, real oy){
	const pts_t *pts=beam->pts;
	const long nxsa=pts->nxsa;
	const real dx=pts->dx;
	dmat* amp=dnew(nxsa*nxsa, 1);
	real sumamp2=0;
	real* amps=P(amp);
	const real l2max=pow(beam->d*0.5, 2);
	real r2waist=pow(waist, 2);
	const real x0=pts->origx[0];
	const real y0=pts->origy[0];
	for(int iy=0; iy<nxsa; iy++){
		real yy=iy*dx+y0;
		for(int ix=0; ix<nxsa; ix++){
			real xx=ix*dx+x0;
			real r2=xx*xx+yy*yy;
			real r2m=pow(xx-ox, 2)+pow(yy-oy, 2);
			real ampi=exp(-r2m/r2waist);
			sumamp2+=pow(ampi, 2);
			if(r2<=l2max){
				amps[iy*nxsa+ix]=ampi;
			}
		}
	}
	/*normalized so that max(otf)=1 for unclipped beam; */
	sumamp2=1./(sqrt(sumamp2));
	dscale(amp, sumamp2);
	return amp;
}
/**
   Tip and tilt of an OPD on the beam: the Zernike tilt weighted by the amplitude.

   @param[out] ttx Tip (radian).
   @param[out] tty Tilt (radian).
   @param[in] beam The beam, with the amplitude set.
   @param[in] opd The OPD (m) on beam->loc.
*/
void beam_tt(real *ttx, real *tty, const beam_t *beam, const dmat *opd){
	if(!beam->imcc){
		error("The amplitude is not set (beam_set_amp()).\n");
	}
	if(PN(opd)!=beam->loc->nloc){
		error("opd has %ld points, but beam->loc has %ld.\n", PN(opd), beam->loc->nloc);
	}
	dmat *tt=dnew(2, 1);
	pts_ztilt(&tt, beam->pts, beam->imcc, P(beam->amp), P(opd));
	*ttx=P(tt, 0);
	*tty=P(tt, 1);
	dfree(tt);
}
/**
   Free the beam.

   @param[in] beam The beam. May be NULL.
*/
void beam_free(beam_t *beam){
	if(!beam) return;
	ptsfree(beam->pts);
	locfree(beam->loc);
	dfree(beam->amp);
	dcellfree(beam->mcc);
	dcellfree(beam->imcc);
	dcellfree(beam->opd);
	free(beam);
}
