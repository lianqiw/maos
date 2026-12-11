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
#ifndef AOS_CUDA_AOS_DRAW_H
#define AOS_CUDA_AOS_DRAW_H
#include "../math/cumath.h"
#include "cpu.h"
/**
   \file cuda/aos/draw.h
   Plotting of GPU arrays with the draw routines of aos (aos/draw.h): the data
   is copied to CPU only if the figure is currently drawn.
*/
void draw_opdamp_gpu(const char* fig, loc_t* loc, const curmat& opd,  cudaStream_t stream,
	const dmat* amp, real zlim,
	const char* title, const char* xlabel, const char* ylabel,
	const char* format, ...) CHECK_ARG(10);
void drawpsf_gpu(const char* fig, curmat& psf, int count, cudaStream_t stream, int log, real psfmin,
	const char* title, const char* xlabel, const char* ylabel,
	const char* format, ...) CHECK_ARG(10);
void curdraw_gpu(const char *fig, curmat &psf, int count, cudaStream_t stream, int log,
	const char *title, const char *xlabel, const char *ylabel,
	const char *format, ...) CHECK_ARG(9);
void cucdraw_gpu(const char *fig, cucmat &psf, int count, cudaStream_t stream, int log,
	const char *title, const char *xlabel, const char *ylabel,
	const char *format, ...) CHECK_ARG(9);
#endif
