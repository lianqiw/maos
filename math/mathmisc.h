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
#ifndef AOS_MATH_MATHMISC_H
#define AOS_MATH_MATHMISC_H
#include "../sys/sys.h"
#include "numtype.h"
/**
   \file mathmisc.h
   A few math routines
*/
/*Angle units*/
extern const real RAD2AS;
extern const real RAD2MAS;
extern const real MAS2RAD;
extern const real AS2RAD;
long double factorial(long n1, long n2);
long gcd(long a, long b);
long lcm(long a, long b);
#define sinc(x) ((x)!=0?(sin(M_PI*x)/(M_PI*x)):1)
//void invsq(long n, double *restrict A);
#define mysqrt(A) (A<0?-sqrt(-A):sqrt(A))
long *invperm(long *p, long np);
long nextpow2(long n);
long nextfftsize(long n);
unsigned long ilog2(unsigned long n);
typedef real(*golden_section_fun)(void *param, real x);
real golden_section_search(golden_section_fun f, void *param, real x1, real x4, real tau);

long wrap_seq(long index, long n);
real wrap2range(real val, real low, real high);
real pchip_wt(int i, float u);
#endif
