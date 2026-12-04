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
/**
   \file zmath.h
   Single precision complex arrays.
*/
#ifndef AOS_MATH_ZMATH_H
#define AOS_MATH_ZMATH_H
#ifndef AOS_LIB_TYPE
#define AOS_LIB_TYPE
#include "type.h"
#include "mat.h"
#include "matreduce.h"
#include "matarith.h"
#include "linalg.h"
#include "matinterp.h"
#include "matimage.h"
#include "matfft.h"
#include "cellmath.h"
#include "sp.h"
#include "matbin.h"
#include "spbin.h"
#endif

#define AOS_ZMAT(A) z##A
#define AOS_SMAT(A) s##A
AOS_MAT_DEF(AOS_ZMAT,fcomplex,float);//;to bypass doxygen problem
AOS_MATREDUCE_DEF(AOS_ZMAT,fcomplex,float);
AOS_MATARITH_DEF(AOS_ZMAT,AOS_SMAT,fcomplex,float);
AOS_CMATARITH_DEF(AOS_ZMAT,AOS_SMAT,fcomplex,float);
AOS_LINALG_DEF(AOS_ZMAT,AOS_SMAT,fcomplex,float);
AOS_MATINTERP_DEF(AOS_ZMAT,AOS_SMAT,fcomplex,float);
AOS_MATIMAGE_DEF(AOS_ZMAT,AOS_SMAT,fcomplex,float);
AOS_MATFFT_DEF(AOS_ZMAT,AOS_SMAT,fcomplex,float);
AOS_CMATFFT_DEF(AOS_ZMAT,AOS_SMAT,fcomplex,float);
AOS_FFT_DEF(AOS_ZMAT,AOS_SMAT);
AOS_CELLMATH_DEF(AOS_ZMAT,AOS_SMAT,fcomplex,float);
AOS_MATBIN_DEF(AOS_ZMAT,fcomplex);
AOS_SP_DEF(AOS_ZMAT,fcomplex,float,fcomplex);
AOS_SPBIN_DEF(AOS_ZMAT,fcomplex);
#endif
