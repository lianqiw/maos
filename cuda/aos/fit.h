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
#ifndef AOS_CUDA_LIB_FIT_H
#define AOS_CUDA_LIB_FIT_H
#include "solve.h"
#include "prop_map.h"
#include "atm.h"
/**
   \file cuda/aos/fit.h
   DM fitting in GPU, as dmfit_rhs() and dmfit_lhs() of aos/dmfit.h, with the
   layers and DMs on square grids.
*/
/**
   Data for aperture bi-linear weighting, used in fitting
*/
class w01_t{
	curmat W1;    /**< The aperture weighting, piston removal*/
	cusp   W0p;   /**< W0 for partial points*/
	cuimat W0f;   /**< index for fully illuminated points.*/
	Real   W0v;   /**< maximum Value of W0*/
	int     nxx;  /**< First dimension of grid*/
	mutable curmat pis;   /**< Temporary data*/
	mutable cupart_t part;/**< Partial sums of the piston removal*/
public:
	w01_t(const dsp* R_W0, const dmat* R_W1, int R_nxx);
	void apply(curcell& out, const curcell& in, stream_t& stream) const;
};
/**
   DM fitting in GPU, made from a dmfit_t (aos/dmfit.h) and the grids of the
   DMs, layers, and fitting pupil (the grids of its aloc, xloc, and floc, with
   the height of each). It implements the right hand side (R, Rt) and, with
   CG, the left hand side (L). The ray tracing optionally goes through cache
   grids of finer sampling (acmap, xcmap). Without layers (xmap is NULL), the
   OPD in the fitting directions is ray traced from a cuatm_t (set_atm()), for
   ideal tomography.
*/
class cufit_t:public cusolve_r,public cusolve_cg{
protected:
    /*the following data are input or intermediate data for the operation*/
    cugrid_t fmap;   /**<Grid of the fitting pupil*/
    cugridcell amap; /**<Grid of each DM*/
    cugridcell xmap; /**<Grid of each layer*/
    cugridcell xcmap;/**<Cache grid of each layer (optional)*/
    int ndm, npsr;
    Array<long> anx, any, xnx, xny;
    w01_t W01;       /**<The aperture weighting on fmap*/
    const cuatm_t *atm;/**<The turbulence for ideal tomography, if xmap is not set. Not owned*/
    Real dt;         /**<Time step for atm*/
    int isim;        /**<Time step index for atm*/
    int nfit;
    cugridcell acmap;
    curcell dmcache;
    curcell xcache;
    curcell opdfit; /**<OPDs defined on ploc for fitting.*/
    curcell opdfit2;/**<OPDs defined on ploc for fitting.*/
    curmat opdfitv;/**<Concatenated version of opdfit. 1 column for each direction*/
    curmat opdfit2v;/**<Concatenated version of opdfit2. 1 column for each direction*/
    curmat fitwt, fitNW, dotNW;
    culoc_t floc;
    dir_t *dir;
    cusp actslave;
    Real tikcr;     /**<Tikhonov regularization added to the left hand side (fit.tikcr scaled as in setup_fit_matrix()).*/
    cusp actT;      /**<Treatment of stuck, extrapolated, and floating actuators included in the CPU HA (dmfit_t.actT).*/
    curcell dmact;  /**<DM commands after actT.*/
    map2map hxp, hxp0, hxp1, ha, ha0, ha1;
    /*PROP_WRAP_T *hxpdata,*hxp0data,*hxp1data;
    PROP_WRAP_T *hapdata;//for moao
    PROP_WRAP_T *hadata,*ha0data,*ha1data;*/
    void do_hxp(const curcell &xin, stream_t &stream);
    void do_hxpt(const curcell &xout, Real alpha, stream_t &stream);
    void do_ha(const curcell &xin, stream_t &stream);
    void do_hat(curcell &xout,  Real alpha, stream_t &stream);
public:
    cufit_t(const dmfit_t *fit, const mapcell *amap, const mapcell *xmap, const map_t *fmap,
        const mapcell *acmap, const mapcell *xcmap, int maxit, int cgwarm);
    virtual ~cufit_t(){
	delete [] dir;
    }
    void set_atm(const cuatm_t *atm_, Real dt_){ atm=atm_; dt=dt_; }
    void set_isim(int isim_){ isim=isim_; }
    virtual void R(curcell &out, Real beta, 
		   curcell &xin, Real alpha, stream_t &stream);
    virtual void L(curcell &out, Real beta, 
		   const curcell &xin, Real alpha, stream_t &stream);
    virtual void Rt(curcell &out, Real beta, 
		    const curcell &xin, Real alpha, stream_t &stream);
};


#endif
