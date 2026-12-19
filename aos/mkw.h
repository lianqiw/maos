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
#ifndef AOS_LIB_MKW_H
#define AOS_LIB_MKW_H
#include "loc.h"
#include "loc.h"
/**
   \file mkw.h
   Contains functions that computes the bilinear weighting function W0, W1
*/
void mkw_amp(const loc_t* loc, const real *amp, dsp **W0, dmat **W1);
void mkw_circular(const loc_t* loc,real cx, real cy,
		   real r,dsp **W0,dmat **W1);
void mkw_annular(const loc_t* loc, real cx, real cy, real cri, real cro, 
		 dsp **W0, dmat **W1);
void mkw_apply(dcell *x, const dsp *W0, const dmat *W1, const dmat *wt);
dcell *mkw_mcc(const dcell *A, const dcell *B, const dsp *W0, const dmat *W1, const dmat *wt);
#endif
