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
#ifndef AOS_LIB_DITHER_H
#define AOS_LIB_DITHER_H
#include "../math/mathdef.h"
/**
   \file dither.h
   Position of a circular dithering, the phase locked loop of the measured
   dithering (dither_pll_add()), the estimation of the dithering amplitude from
   the measured signal, and the optical gain update of CoG (dither_gain_update()).
*/
void dither_position(real* cs, real* ss, int alfsm, int dtrat, int npoint, int isim, real deltam);
real dither_amp_calc(dmat **res, const dmat *signal, long dtrat, long npoint, int detrend, int combine);
/**
   Accumulation of the images and gradients of a WFS with tip/tilt dithering,
   for the model images of the matched filter and the optical gain of CoG. In
   each frame, dither_acc_add() adds the images (or the gradients) weighted by
   the dithering phase (cs, ss from dither_position()); at the end of each cycle
   of the phase locked loop, dither_acc_cycle() adds them, scaled, to i0, gx, gy
   (or gg0), which the caller uses and resets (dither_acc_reset()).
*/
typedef struct dither_acc_t{
	dcell *imb;  /**<Sum of the images of the cycle.*/
	dcell *imx;  /**<Sum of the images of the cycle weighted by cs.*/
	dcell *imy;  /**<Sum of the images of the cycle weighted by ss.*/
	dcell *i0;   /**<Average image of each subaperture, accumulated over cycles.*/
	dcell *gx;   /**<Derivative of the image along x (per radian of dithering), accumulated over cycles.*/
	dcell *gy;   /**<Derivative of the image along y, accumulated over cycles.*/
	dmat *ggm;   /**<Gradients x of the cycle weighted by cs, and y by ss (2*nsa).*/
	dmat *gg0;   /**<Ratio of the measured to the applied dithering of each gradient (optical gain), accumulated over cycles.*/
}dither_acc_t;
void dither_acc_add(dither_acc_t *acc, const dcell *ints, const dmat *grad, int tt, real cs, real ss);
void dither_acc_cycle(dither_acc_t *acc, real scale1, real scale2);
void dither_acc_reset(dither_acc_t *acc);
void dither_acc_free(dither_acc_t *acc);
real dither_pll_add(real delta, real tx, real ty, real cs, real ss, real amp, real gpll, int pllrat);
real dither_gain_update(dmat *gradscale, const dmat *gg0, real a2m, real a2me, real gog);
#endif
