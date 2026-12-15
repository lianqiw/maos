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
#ifndef AOS_CUDA_LIB_SHWFS_H
#define AOS_CUDA_LIB_SHWFS_H
#include "../math/cumath.h"
#include "cpu.h"
#include "noise.h"
/**
   \file cuda/aos/shwfs.h
   Shack-Hartmann WFS in GPU. GPU version of shwfs_ints() in aos/shwfs_ints.c.
*/
/**
   An elongation transfer function in GPU, one column for each subaperture.
*/
struct cuetf_t{
	cucmat etf;
	const etf_t *src;/**<The CPU ETF copied to etf, for reuse. Not dereferenced.*/
	cuetf_t():src(NULL){
	}
};
/**
   The detector transfer function of a wavelength in GPU: nominal (one column,
   or one for each subaperture), or the ETF with the nominal fused in.
*/
struct cudtf_t{
	curmat nominal;/**<DTF, used without ETF*/
	cuetf_t etf[2];/**<ETF and the second ETF for interpolation*/
};
/**
   Physical optics images of a Shack-Hartmann WFS in GPU (shwfs_ints()). The
   constructor takes the geometry from the aos structs and makes the work
   arrays and FFT plans. The inputs that the caller may share between WFS
   (amp, dtf, srot, pixoffx, pixoffy, lltamp) are public GPU arrays assigned
   by the caller.
*/
struct cushwfs_t{
private:
	int igpu;             /**<CUDA device of the data*/
	stream_t *stream_own; /**<Stream made here if none is given*/
	stream_t *pstream;    /**<Stream used for all operations*/
	int nsa;              /**<Number of subapertures*/
	int nx;               /**<Number of OPD points along each side of a subaperture*/
	int nwvf;             /**<FFT size of the subaperture wavefront*/
	int notfx, notfy;     /**<Size of the OTF (PSF)*/
	int pixpsax, pixpsay; /**<Number of pixels of each subaperture*/
	Real pixthetax, pixthetay;/**<Pixel size (radian)*/
	Real dx;              /**<OPD sampling (m)*/
	Real areascale;       /**<Intensity scaling of the subapertures*/
	Array<Real, Cpu> wvl; /**<Wavelength (m) of each DTF*/
	int msa;              /**<Number of subapertures in each batch of FFTs*/
	int nlx, nlwvf;       /**<Uplink: OPD size and its FFT size. 0 without uplink.*/
	Real lltdx;           /**<Uplink OPD sampling (m)*/
	cucmat wvf;           /**<Work array: subaperture wavefront, nwvf*nwvf*msa*/
	cucmat psfw;          /**<Work array: subaperture PSF/OTF of notfx*notfy*msa; same as wvf if the sizes are equal*/
	cucmat psfout;        /**<Work array for complex PSF output*/
	cucmat psfstat;       /**<Work array for the PSF without tip/tilt (pistat)*/
	cucmat lltwvf;        /**<Work array: uplink wavefront*/
	cucmat lltotfc;       /**<Work array: uplink OTF sampled as the downlink OTF*/
	cucmat lltotfc2;      /**<Work array: uplink OTF sampled as the downlink wavefront*/
	cufftHandle plan_wvf, plan_psf, lltplan_wvf, lltplan_lotfc, lltplan_lotfc2;
	cushwfs_t(const cushwfs_t&)=delete;
	cushwfs_t& operator=(const cushwfs_t&)=delete;
public:
	curmat amp;           /**<Input: amplitude on lenslet->pts, nx*nx*nsa*/
	Array<cudtf_t> dtf;   /**<Input: DTF or ETF of each wavelength*/
	curmat srot;          /**<Input: angle of the radial pixels of each subaperture. Empty: x/y pixels.*/
	curmat pixoffx;       /**<Input: offset (pixel) of the image along x of each subaperture. May be empty.*/
	curmat pixoffy;       /**<Input: offset (pixel) of the image along y of each subaperture. May be empty.*/
	curmat lltamp;        /**<Input: amplitude of the uplink on its pts*/
	curmat saa;           /**<Input: subaperture normalized area (grad())*/
	curmat mtche;         /**<Input: matched filter gradient operator (grad())*/
	curmat i0sum;         /**<Input: sum of i0 of each subaperture, or of the pixels in the CoG (grad())*/
	Real i0sumsum;        /**<Input: sum of i0sum (grad())*/
	curmat cogmask;       /**<Input: CoG mask (grad())*/
	curmat i0;            /**<Input: model image of each subaperture for correlation (grad())*/
	cunoise_t noise;      /**<Noise of the images, used by the C interface (gpu_shwfs_noise()) if seeded*/
	Real rne;             /**<Read out noise (noise)*/
	Real bkgrnd;          /**<Background per pixel (noise)*/
	Real bkgrndc;         /**<Background per pixel removed by calibration (noise)*/
	curmat qe;            /**<Quantum efficiency of each pixel (noise). May be empty.*/
	curmat bkgrnd2;       /**<Background image (noise). May be empty.*/
	curmat bkgrnd2c;      /**<Background image removed by calibration (noise). May be empty.*/
	Real rbsum;           /**<Sum of the residual background (bkgrnd-bkgrndc, bkgrnd2-bkgrnd2c) of all pixels (grad() with bkgrnd)*/
	cushwfs_t(const shwfs_lenslet_t *lenslet, const shwfs_det_t *det, const beam_t *uplink,
		int nwvl, int psfout, int pistat, stream_t *stream);
	~cushwfs_t();
	stream_t &Stream(){ return *pstream; }
	int Igpu() const{ return igpu; }
	int Nsa() const{ return nsa; }
	int Pixpsax() const{ return pixpsax; }
	int Pixpsay() const{ return pixpsay; }
	void ints(curcell &ints, const Real *opd, const curmat *uplink_opd, real etf2wt, Real siglev, const dmat *wvlwts,
		cuccell *wvfout, curcell *pistatout, const curmat *gradref, int pistat_corner);
	int grad(curmat &grad, const curcell &ints, int type, int sigmatch, Real siglev, Real cogthres, Real cogoff,
		Real saat, Real saasum, int withbkgrnd=0);
	/**Whether grad() computes the gradients of pixel processing type (enum PTYPE); others are done in CPU.*/
	static int GradOnGpu(int type){ return type==0||type==PTYPE_MF||type==PTYPE_COG||type==PTYPE_CORR; }
};
void cuztilt(Real* restrict g, Real* restrict opd, const int nsa, const Real dx, const int nx, Real* imcc,
	const Real(*orig)[2], const Real* restrict amp, Real alpha, cudaStream_t stream);
void cu_fieldstop(curmat& opd, curmat& amp, int* embed, int nembed, curmat& fieldstop, Real wvl, cufftHandle fftplan,
	cudaStream_t stream);
#endif
