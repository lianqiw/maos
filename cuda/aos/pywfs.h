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
#ifndef AOS_CUDA_LIB_PYWFS_H
#define AOS_CUDA_LIB_PYWFS_H
#include "../math/cumath.h"
#include "cpu.h"
#include "noise.h"
/**
   \file cuda/aos/pywfs.h
   Pyramid WFS in GPU. GPU version of aos/pywfs.c.
*/
/**
   GPU data of a pyramid WFS, made from a pywfs_t (aos/pywfs.h), which it keeps
   a pointer to (not owned) for the configuration and the optical gain. Holds
   copies of the static data and the work arrays and FFT plans, so it can be
   used repeatedly without other setup. One per WFS that runs concurrently.
*/
struct cupywfs_t{
private:
	const pywfs_t *pywfs; /**<The CPU pyramid WFS. Not owned.*/
	int igpu;             /**<CUDA device of the data*/
	stream_t *stream_own; /**<Stream made here if none is given*/
	stream_t *pstream;    /**<Stream used for all operations*/
	curmat amp;           /**<Amplitude map on pywfs->locfft->loc*/
	curmat saa;           /**<Subaperture normalized area*/
	curmat gradoff;       /**<Gradient of a flat wavefront (pywfs->gradoff)*/
	culoc_t saloc;        /**<Subaperture lower left corners*/
	Array<culoc_t> msaloc;/**<Mishaped saloc of each sub-pupil, if any*/
	NumCell<int, Gpu> embed;/**<Embedding of the OPD into the FFT grid, for each wavelength*/
	Array<int> nembed;    /**<FFT grid size, for each wavelength*/
	cuccell pyramid;      /**<Pyramid OTF, for each wavelength*/
	cucmat nominal;       /**<Detector transfer function*/
	cuccell wvf;          /**<Work array: PSF in focal plane, for each wavelength*/
	cucmat otf;           /**<Work array: truncated OTF*/
	curmat psf;           /**<Work array: pupil image accumulated during modulation*/
	curmat isum;          /**<Work array: total intensity*/
	Array<cufftHandle> plan_wvf;/**<FFT plan for wvf, for each wavelength*/
	cufftHandle plan_otf; /**<FFT plan for otf and psf*/
	cupywfs_t(const cupywfs_t&)=delete;
	cupywfs_t& operator=(const cupywfs_t&)=delete;
public:
	int plot;             /**<Plot the PSF and pupil images (set by the caller)*/
	cunoise_t noise;      /**<Noise of the intensities, used by the C interface (gpu_pywfs_noise()) if seeded*/
	Real rne;             /**<Read out noise (noise)*/
	Real bkgrnd;          /**<Background per pixel (noise)*/
	cupywfs_t(const pywfs_t *pywfs, const dmat *amp, const dmat *saa, stream_t *stream);
	~cupywfs_t();
	stream_t &Stream(){ return *pstream; }
	int Igpu() const{ return igpu; }
	const pywfs_t *Pywfs() const{ return pywfs; }
	long Nsa() const{ return saloc.Nloc(); }
	void ints(curmat &ints, const curmat &opd, Real siglev);
	void grad(curmat &grad, const curmat &ints);
	dmat *mkg(const loc_t *locin, const loc_t *locfft, const dmat *mod, real displacex, real displacey);
};
/**
   The pyramid WFS under the name of the C interface (aos/wfs_gpu.h). maos makes
   its GPU pyramid WFS as gpu_pywfs_t so that pywfs_mkg() can use it (pywfs_t.gpu).
*/
struct gpu_pywfs_t:public cupywfs_t{
	using cupywfs_t::cupywfs_t;
};
#endif
