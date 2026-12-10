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
#ifndef AOS_CUDA_LIB_ATM_H
#define AOS_CUDA_LIB_ATM_H
#include "../math/cumath.h"
#include "cpu.h"
/**
   \file cuda/aos/atm.h
   Turbulence layers in GPU and ray tracing of them, as atm_opd() (aos/turbulence.h).
*/
/**
   Turbulence layers in the memory of one GPU, either complete (periodic,
   wrapped when ray traced) or a window of each layer that the caller moves
   with the wind (set_window()) when the screens do not fit in GPU memory. The
   layers may be scaled in time (set_time(): r0 variation, or frames of
   turbulence interpolated in time).
*/
struct cuatm_t{
private:
	int igpu;        /**<CUDA device of the data*/
	cumapcell atm;   /**<The layers, or the windows of the layers*/
	int full;        /**<1: complete periodic layers; 0: windows*/
	dmat *atmscale;  /**<Scaling of each time step (r0 variation). NULL for 1*/
	int dtrat;       /**<If not 0: the layers are frames in time, each used for dtrat steps*/
	int interp;      /**<Interpolation between the frames in time (atm_interp())*/
	int nps;         /**<Number of frames used at a time with dtrat*/
	cuatm_t(const cuatm_t&)=delete;
	cuatm_t& operator=(const cuatm_t&)=delete;
public:
	cuatm_t():igpu(0), full(0), atmscale(NULL), dtrat(0), interp(0), nps(0){
		DO(cudaGetDevice(&igpu));
	}
	~cuatm_t(){ dfree(atmscale); }
	int Igpu() const{ return igpu; }
	long N() const{ return atm.N(); }
	const cumap_t &operator[](long ips) const{ return atm[ips]; }
	int Full() const{ return full; }
	void set_full(const mapcell *atmc);
	void set_full(const cuatm_t &other);
	void init_window(const mapcell *atmc, long nx0, long ny0);
	void set_window(long ips, const Real *data, real ox, real oy);
	void set_time(const dmat *atmscale, int dtrat, int interp, int nps);
	void prop(Real *phiout, const culoc_t &loc, Real hs, Real hc, Real thetax, Real thetay,
		Real misregx, Real misregy, Real dt, int isim, Real alpha, cudaStream_t stream) const;
};
#endif
