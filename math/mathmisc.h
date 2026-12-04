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
#ifndef AOS_LIB_MATHMISC_H
#define AOS_LIB_MATHMISC_H
#include "../sys/sys.h"
/**
   \file mathmisc.h
   A few math routines
*/
long double factorial(long n1, long n2);
long calc_gcd(long a, long b);
long calc_lcm(long a, long b);
#define sinc(x) ((x)!=0?(sin(M_PI*x)/(M_PI*x)):1)
//void invsq(long n, double *restrict A);
#define mysqrt(A) (A<0?-sqrt(-A):sqrt(A))
long *invperm(long *p, long np);
void maxminlong(const long *restrict p, long N,
		long *restrict max, long *restrict min);
long nextpow2(long n);
long nextfftsize(long n);
unsigned long mylog2(unsigned long n);
typedef real(*golden_section_fun)(void *param, real x);
real golden_section_search(golden_section_fun f, void *param, real x1, real x4, real tau);
spint *readspint(file_t *fp, long* nx, long* ny);
int readvec(void *p, uint32_t magic_p, uint32_t magic_file, size_t size, size_t nmemb, file_t *fp);

long wrap_seq(long index, long n);
real wrap2range(real val, real low, real high);
real pchip_wt(int i, float u);
#endif
