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
   Dithering to measure the optical gain of a WFS or its model images during
   closed loop: a circular tip/tilt dithering (e.g., with the uplink steering
   mirror of an LGS) or the dithering of DM modes, whose phase is locked to the
   command by a phase locked loop (PLL) and whose applied and measured
   amplitudes are estimated by synchronous detection every pllrat WFS frames;
   the images (matched filter i0, gx, gy) or the gradients (CoG gain) are
   accumulated in these cycles and used every ograt cycles.

   The loop is a dither_t, made by dither_new() from a dither_cfg_t. Each
   simulation step, dither_cmd() gives the dithering command to apply; each WFS
   frame, dither_acc_ints() adds the images (optional) and dither_step() takes
   the applied and the measured dithering signals (and the gradients for the CoG
   gain), runs the PLL, the amplitude estimates, and the accumulation cycles,
   and flags (dither_due()) the estimates (DITHER_PLLOUT) and the updates
   (DITHER_OGOUT); dither_est() is the estimate of the dithering in the
   measured tip/tilt to remove. At an update, dither_i0() gives the averaged
   images and their derivatives, and dither_gain() updates the gradient gain.
   The primitives (dither_position(), dither_pll_add(), dither_amp_calc(),
   dither_acc_t, dither_gain_update()) can also be used alone.
*/
void dither_position(real* cs, real* ss, int alfsm, int dtrat, int npoint, int isim, real deltam);
real dither_amp_calc(dmat **res, const dmat *signal, long stride, long npoint, int detrend, int combine);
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
/**
   Events of the dithering loop at a WFS frame, given by dither_due() (the count
   of the event) and returned by dither_step() (a bit mask).
*/
enum DITHER_EVENT{
	DITHER_PLLOUT=1, /**<Estimate of the phase (deltam) and the amplitudes (a2m, a2me) at the end of a PLL cycle.*/
	DITHER_OGACC=2,  /**<End of an accumulation cycle (after ogskip) of the images or gradients.*/
	DITHER_OGOUT=4   /**<Update of the model images or the gradient gain (dither_i0(), dither_gain()).*/
};
/**
   Input of dither_new(). Set it with designated initializers; fields that are
   not set are 0. The time steps (isim) are simulation steps, of which a WFS
   frame is dtrat (the frames end at steps isim with (isim+1)%dtrat==0). The
   other counts are in WFS frames (npoint, pllskip, pllrat) or PLL cycles
   (ogskip, ograt), as the parameters of maos (powfs.dither_*), so that the
   loop is the same in time when dtrat and the simulation step change together.
*/
typedef struct dither_cfg_t{
	int mode;      /**<1: tip/tilt dithering. >1: dithering of nmod DM modes (the mode shapes are the caller's). -1: no dithering; the images are only averaged (dither_acc_ints(), dither_i0()), e.g., for the sodium profile fitting.*/
	int nmod;      /**<Number of dithered modes measured (mode>1; 1 if 0). Tip/tilt dithering uses 2 (x and y).*/
	int dtrat;     /**<Simulation steps per WFS frame (1 if 0).*/
	int npoint;    /**<WFS frames per dithering period.*/
	real amp;      /**<Amplitude of the tip/tilt dithering command (radian; mode 1).*/
	real alfsm;    /**<Latency (simulation steps) of the tip/tilt dithering command, in addition to that of a WFS frame (mode 1).*/
	real gpll;     /**<Gain of the PLL (1 corrects the phase error of a cycle in one cycle; mode 1).*/
	int pllskip;   /**<WFS frames before the PLL and the amplitude estimates start.*/
	int pllrat;    /**<WFS frames per estimate of the phase and amplitudes (PLL cycle).*/
	int ogskip;    /**<PLL cycles, after pllskip, before the accumulation starts.*/
	int ograt;     /**<PLL cycles per update.*/
	real gdrift;   /**<Gain of deltao, the phase offset set by an outer loop, added to the PLL estimate (mode 1).*/
	real glpf;     /**<Gain of the low pass filter of the model images (dither_i0(); 1 if 0): 1 replaces them.*/
	real gog;      /**<Gain (power) of the gradient gain update (dither_gain()).*/
	int ogsingle;  /**<A single gain for all gradients (dither_gain()) even when the gradients are accumulated.*/
	int detrend;   /**<Remove the linear trend of the signals before the amplitude estimates.*/
}dither_cfg_t;
/**
   The dithering loop, made by dither_new() and freed by dither_free().
*/
typedef struct dither_t{
	dither_cfg_t cfg; /**<The input (a copy).*/
	real delta;   /**<Phase offset (radian) of the measured tip/tilt dithering, integrated by the PLL every frame.*/
	real deltam;  /**<Phase offset in use: delta (plus gdrift*deltao) at the last estimate.*/
	real deltao;  /**<Phase offset set by an outer loop (e.g., the angle drift of the model images), added with gain gdrift.*/
	real cs;      /**<Cosine of the dithering position of the last frame (dither_position()).*/
	real ss;      /**<Sine of the dithering position of the last frame.*/
	real a2m;     /**<Amplitude of the applied dithering (of the first mode), at the last estimate; for tip/tilt dithering with dtrat>1, of its average over a WFS frame.*/
	real a2me;    /**<Amplitude of the measured dithering (of the first mode), at the last estimate; scaled by dither_gain() with the gain.*/
	dmat *a2mv;   /**<Amplitude of the applied dithering of each mode (mode>1).*/
	dmat *a2mev;  /**<Amplitude of the measured dithering of each mode (mode>1).*/
	int ogstart;  /**<WFS frames before the accumulation starts (pllskip+ogskip*pllrat).*/
	int ognframe; /**<WFS frames per update (ograt*pllrat).*/
	dmat *hcmd;   /**<Applied signal of the frames of the PLL cycle (nmod*pllrat; mode>0).*/
	dmat *hmeas;  /**<Measured signal of the frames of the PLL cycle (nmod*pllrat; mode>0).*/
	int nupdate;  /**<Number of updates so far (dither_i0(), dither_gain()).*/
	dither_acc_t acc; /**<Accumulated images (i0, gx, gy) and gradients (gg0).*/
}dither_t;
dither_t *dither_new(const dither_cfg_t *cfg);
void dither_free(dither_t *dither);
int dither_due(const dither_t *dither, int isim, int event);
void dither_cmd(real *cx, real *cy, const dither_t *dither, int isim);
void dither_pos(real *cs, real *ss, const dither_t *dither, int isim);
void dither_acc_ints(dither_t *dither, const dcell *ints, int isim);
int dither_step(dither_t *dither, int isim, const dmat *cmd, const dmat *meas, const dmat *grad);
void dither_est(real *tx, real *ty, const dither_t *dither);
real dither_i0(dither_t *dither, dcell *i0, dcell *gx, dcell *gy, int icol);
real dither_gain(dither_t *dither, dmat *gradscale, dmat *gradscale2);
#endif
