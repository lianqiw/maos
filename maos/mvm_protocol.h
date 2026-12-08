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
#ifndef AOS_MAOS_MVM_PROTOCOL_H
#define AOS_MAOS_MVM_PROTOCOL_H
#include "../math/numtype.h"
/**
   \file mvm_protocol.h

   The data types and commands of the MVM between maos (mvm_client.c) and the GPU
   MVM daemon (cuda/test/mvm_daemon.cu), which includes only this header of maos.
*/
#define USE_SHORT 0
#if USE_SHORT
#define GSCALE 2062650000. //convert grad to int
#define GSCALE1 4.848132257047973e-10 //convert back
#define ASCALE 1.e9 //convert DM commands to int
#define ASCALE1 1.e-9 //convert int to DM commands
typedef short GReal; //type used for gradients
typedef short AReal; //type used for actuator commands
#else
#if CUDA_DOUBLE
typedef real GReal;
typedef real AReal;
#else
typedef float GReal;
typedef float AReal;
#endif
#define GSCALE 1
#define GSCALE1 1
#define ASCALE 1
#define ASCALE1 1
#endif
#define N_CMD 4
enum{
    GPU_MVM_ZERO,
    GPU_MVM_M,
    GPU_MVM_G,
    GPU_MVM_A,
};
#endif
