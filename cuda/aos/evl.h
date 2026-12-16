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
#ifndef AOS_CUDA_LIB_EVL_H
#define AOS_CUDA_LIB_EVL_H
#include "../math/cumath.h"
#include "cpu.h"
/**
   \file cuda/aos/evl.h
   Science evaluation of OPDs on an aperture in GPU: piston/tip/tilt (and NGS
   mode) inner products as loc_calc_ptt(), and PSF or Strehl as locfft_psf().
*/
/**
   GPU data for the evaluation of OPDs on an aperture, made from the aperture
   loc and amplitude and, for PSFs, a locfft_t (aos/locfft.h) on the same loc.
   Holds copies of the static data and the FFT plans, so it can be used
   repeatedly without other setup. The OPD inner products are computed in GPU
   and turned into wavefront error and coefficients in CPU by ptt_post(), so
   that the results of several OPDs can be copied back together.
*/
struct cuevl_t{
private:
	int igpu;             /**<CUDA device of the data*/
	stream_t *stream_own; /**<Stream made here if none is given*/
	stream_t *pstream;    /**<Stream used for all operations*/
	culoc_t loc;          /**<The aperture loc*/
	curmat amp;           /**<Amplitude on loc*/
	curmat imcc;          /**<Inverse of the piston/tip/tilt mode covariance*/
	dmat *imcc_cpu;       /**<imcc in CPU, for ptt_post()*/
	real ipcc;            /**<Inverse of piston mode norm*/
	real ampsum;          /**<Sum of amp*/
	Array<int> nembed;    /**<FFT grid size, for each wavelength*/
	Array<int> psfsize;   /**<Size of the PSF (1: Strehl only), for each wavelength*/
	Array<Real> wvl;      /**<Wavelength (m)*/
	NumCell<int, Gpu> embed;/**<Embedding of the OPD into the FFT grid, for each wavelength*/
	Array<cuplan_t> plan;/**<FFT plan of each wavelength*/
	curmat mod;           /**<Orthonormal modes on loc (nloc*nmod) for mod_inn(), shared (e.g., between directions)*/
	curmat wopd;          /**<Work array of mod_inn(): amp.*opd*/
	cupart_t part;        /**<Partial sums of the reductions, in pstream*/
	cuevl_t(const cuevl_t&)=delete;
	cuevl_t& operator=(const cuevl_t&)=delete;
public:
	cuevl_t(const loc_t *loc, const dmat *amp, const locfft_t *locfft, const lmat *psfsize, stream_t *stream);
	~cuevl_t();
	stream_t &Stream(){ return *pstream; }
	int Igpu() const{ return igpu; }
	const culoc_t &Loc() const{ return loc; }
	culoc_t &Loc(){ return loc; }
	long Nloc() const{ return loc.Nloc(); }
	int Nwvl() const{ return (int)wvl.N(); }
	int Psfsize(int iwvl) const{ return psfsize[iwvl]; }
	real Ampsum() const{ return ampsum; }
	void ptt_inn(Real *cc, const Real *opd);
	void ngsmod_inn(Real *cc, const Real *opd);
	void ptt_coeff(Real *coeff, const Real *cc);
	int ptt_post(real *rmsout, real *coeffout, const Real *ccb) const;
	void set_mod(const curmat &mod_);
	int Nmod() const{ return (int)mod.Ny(); }
	void mod_inn(Real *cc, const Real *opd);
	static void mod_post(real *rmsout, real *coeffout, const Real *ccb, int nmod);
	void psf(cuccell &psfs, const curmat &opd);
	void psf_add(curmat *psf, const curmat &opd, int iwvl=-1);
};
#endif
