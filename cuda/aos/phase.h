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
#ifndef AOS_CUDA_LIB_PHASE_H
#define AOS_CUDA_LIB_PHASE_H
#include "../math/cumath.h"
#include "cpu.h"
#include <vector>
/**
   \file cuda/aos/phase.h
   Phase retrieval in GPU. GPU version of aos/phase.c.
*/
/**
   Gerchberg-Saxton phase retrieval in GPU, as gerchberg_saxton()
   (aos/phase.c), for a pupil amplitude and modes, which are copied to GPU
   with the work arrays and the FFT plan, so that it can be used repeatedly.
*/
struct cugs_t{
private:
	int igpu;        /**<CUDA device of the data*/
	stream_t stream; /**<Stream used for all operations*/
	long nx1, ny1;   /**<Size of the pupil amplitude*/
	long nx, ny;     /**<Size of the FFT grid (the pupil embedded)*/
	long ox, oy;     /**<Offset of the pupil in the FFT grid, as dembed()*/
	curmat amp1;     /**<Pupil amplitude (nx1*ny1)*/
	curmat mode;     /**<Modes (nx1*ny1 by nmod), or empty*/
	curmat rmod;     /**<Modal reconstructor (nmod by nx1*ny1)*/
	curmat amp2;     /**<Work array: focal plane amplitude embedded and FFT shifted (nx*ny)*/
	cucmat wvf;      /**<Work array: the field (nx*ny)*/
	curmat phi;      /**<Work array: the pupil phase (nx1*ny1)*/
	curmat phib;     /**<Work array: the initial pupil phase (nx1*ny1)*/
	curmat mv;       /**<Work array: the modal estimate (nmod)*/
	cuplan_t plan;/**<FFT plan of wvf*/
	cugs_t(const cugs_t&)=delete;
	cugs_t& operator=(const cugs_t&)=delete;
public:
	cugs_t(const dmat *amp1, const dmat *mode, const dmat *rmod, real fembed);
	~cugs_t();
	int Igpu() const{ return igpu; }
	void solve(dmat **pphi1, dmat **mphi1, const dmat *amp2, const dmat *phi1b, int nrep);
};
/**
   Joint Gerchberg-Saxton phase retrieval of several subapertures in GPU, as
   gerchberg_saxton_joint() (aos/phase.c): the iterations of all subapertures
   run in lockstep in one stream, and their pupil phases are projected onto the
   modes together.
*/
struct cugs_joint_t{
private:
	/**The data of a subaperture.*/
	struct sa_t{
		long nx1, ny1;   /**<Size of the pupil amplitude*/
		long nx, ny;     /**<Size of the FFT grid*/
		long ox, oy;     /**<Offset of the pupil in the FFT grid, as dembed()*/
		long off;        /**<Offset of the subaperture in the stacked phase*/
		curmat amp1;     /**<Pupil amplitude (nx1*ny1)*/
		curmat amp2;     /**<Work array: focal plane amplitude embedded and FFT shifted (nx*ny)*/
		cucmat wvf;      /**<Work array: the field (nx*ny)*/
		cuplan_t plan;   /**<FFT plan of wvf*/
	};
	int igpu;        /**<CUDA device of the data*/
	stream_t stream; /**<Stream used for all operations*/
	std::vector<sa_t> sa;/**<The subapertures*/
	curmat mode;     /**<Stacked modes (points of all subapertures by nmod)*/
	curmat rmod;     /**<Joint modal reconstructor (nmod by points)*/
	curmat phi;      /**<Work array: the stacked pupil phase*/
	curmat mv;       /**<Work array: the modal estimate (nmod)*/
	cugs_joint_t(const cugs_joint_t&)=delete;
	cugs_joint_t& operator=(const cugs_joint_t&)=delete;
public:
	cugs_joint_t(const dcell *amp1, const dmat *mode, const dmat *rmod, real fembed);
	~cugs_joint_t();
	int Igpu() const{ return igpu; }
	void solve(dmat **mphi1, const dcell *amp2, int nrep);
};
/**
   The joint phase retrieval under the name of the C interface (aos/phase_gpu.h).
*/
struct gpu_gs_joint_t:public cugs_joint_t{
	using cugs_joint_t::cugs_joint_t;
};
/**
   The phase retrieval under the name of the C interface (aos/phase_gpu.h).
*/
struct gpu_gs_t:public cugs_t{
	using cugs_t::cugs_t;
};
#endif
