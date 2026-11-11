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
   \file maos/utils.h
*/

#ifndef __AOS_UTILS_H
#define __AOS_UTILS_H
#include "parms.h"
#include "types.h"


void remove_lock(int *fdlock, char **fnlock, long *seeds, long nseed, long iseed, int success);
arg_t* parse_args(int argc, const char *argv[]);
void free_arg(arg_t** parg);
char *evl_keywords(const parms_t *parms, const aper_t *aper, int ievl, int iwvl, int isim);
void evl_psf_push(zfarr *ca, long i, const dmat *psf, real psfcrop, real psftot, long *pcrop);

void maxapriori(real *g, const dmat *ints, const parms_t *parms, 
		const powfs_t *powfs, int iwfs, long isa, int noisy,
		real bkgrnd, real rne);
void wfslinearity(const parms_t *parms, powfs_t *powfs, const int iwfs);
void lgs_wfs_sph_psd(const parms_t *parms, powfs_t *powfs, recon_t *recon, const int iwfs);
real wfsfocusadj(sim_t *simu, int iwfs);
void shwfs_grad(dmat **pgrad, dmat *ints[], const parms_t *parms, const powfs_t *powfs, int iwfs, int phytype);
dcell *readwfs(const char *file, const parms_t *parms, int ipowfs);

/**
   Create first order low pass filter coeffcient $\alpha$ from cross over frequency $f_c$ and sampling rate $T_s$. With exponential smoothing we have
   $$y[k] =\alpha u[k]+\left(1 - \alpha\right)y[k-1]\quad\text{where}\quad\alpha = 1 - e^{-\omega_{c} \cdot T_{s}}$$
   The time constant $\tau$ is $1/\omega_{c}$ and the -3dB frequency is $\omega_{c}/(2\pi)$.
   Can also be used for integrator based offloading with the desired corner frequency.
   See also https://en.wikipedia.org/wiki/Exponential_smoothing#Time_constant

   @param[in] fc Cross over frequency (Hz).
   @param[in] dt Sampling period (s).
   @return Filter coefficient $\alpha$: 1 if fc*dt>=1 and 0 if fc<=0.
*/
static inline real fc2lp(real fc, real dt){
    if(fc*dt>=1){
	    return 1.;
    }else if(fc>0){
	    return 1.-exp(-2.*M_PI*fc*dt);
    }else{
        return 0;
    }
}
real average_powfs(dmat* vec, lmat* wfs, int replace);
void wfsgrad_llt_tt(real *ttx, real *tty, sim_t *simu, int iwfs, int isim);
dmat *wfsgrad_lltopd(sim_t *simu, int iwfs, int isim, real hs);
void wfsgrad_lltopd_tt(real *ttx, real *tty, const llt_t *llt, const dmat *lltopd);
void wait_dmreal(sim_t*simu, int isim);
void post_dmreal(sim_t *simu);
void addlow2dm(dcell** dmval, const parms_t *parms, const recon_t *recon, const dcell* low_val, real gain);
void mode_ar1(dmat *ts, long i0, long n, real rms, int rmmean, real rho, rand_t *rstat);
void mode_screen_add(dmat *opd, const dsp *hmode, const dmat *ts, const dmat *cmd, int isim);
#endif
