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
#ifndef AOS_CUDA_AOS_CPU_H
#define AOS_CUDA_AOS_CPU_H
#ifdef HAVE_CONFIG_H
#include "config.h"
#endif
/**
   \file cuda/lib/cpu.h
   The CPU routines of aos (lib/aos.h), with C linkage (they are compiled as C,
   except in C++ mode), for the GPU code of cuda/lib, cuda/sim, and cuda/recon.
   cuda/math uses only math (cuda/math/gpu_math.h).
*/
#if defined(__cplusplus) && !USE_CPP
extern "C"{
#endif
#include "../../lib/aos.h"
#if defined(__cplusplus) && !USE_CPP
}
#endif
#endif
