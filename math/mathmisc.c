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
#include <stdint.h>
#include "numtype.h"
#include "mathmisc.h"
/**arcsec in unit of radian*/
const real AS2RAD=4.848136811095360e-06;
/**milli-arcsecond in unit of radian*/
const real MAS2RAD=4.848136811095360e-09;
/**radian in unit of arcsec*/
const real RAD2AS=206264.8062470964;
/**radian to milli-arcsecond*/
const real RAD2MAS=206264806.2470964;
#include "blas.h"
#define check_vec(p,N) (p?(N?1:0):(N?(error("p is null but N is not 0\n"),0):0))
/**
   Compute the factorial from n1 to n2, i.e., the product n1*(n1+1)*...*n2. Overflow LONG if n2>20, so we use long
   double as output.

   @param[in] n1 First factor.
   @param[in] n2 Last factor.
   @return The product n1*(n1+1)*...*n2, or 1 if n2<n1.
*/
long double factorial(long n1, long n2){
	long double fact=1;
	while(n2>=n1){
		fact*=n2--;
	}
	if(isinf(fact)){
		error("Factorial overflows\n");
	}
	return fact;
}

/**
   Compute the greatest common divisor.

   @param[in] a One value.
   @param[in] b Another value. The order of a and b does not matter.
   @return The greatest common divisor of a and b (non-negative).
*/
long gcd(long a, long b){
	if(a<0) a=-a;
	if(b<0) b=-b;
	if(a==b || b==0){
		return a;
	}else if(a>b){
		return gcd(b, a%b);
	}else{
		return gcd(b, a);
	}
}
/**
   Compute the least common multiple.

   @param[in] a One value.
   @param[in] b Another value.
   @return The least common multiple of a and b (non-negative), or 0 if both are 0.
*/
long lcm(long a, long b){
	if(a<0) a=-a;
	if(b<0) b=-b;
	if(a==0&&b==0){
		return 0;
	}else{
		return a*(b/gcd(a,b));
	}
}
/**
   Invert a permutation vector.
   A=B(p) <==> A(pi)=B

   @param[in] p The permutation vector.
   @param[in] np Length of p.
   @return The inverse permutation vector, or NULL if p is NULL. Newly allocated; the caller frees it.
*/
long* invperm(long* p, long np){
	if(!check_vec(p, np)) return NULL;
	long* restrict pi=mymalloc(np, long);/*inverse of p */
	for(long irow=0; irow<np; irow++){
		pi[p[irow]]=irow;
	}
	return pi;
}


/**
   Find the next number that is power of 2.

   @param[in] n The input number.
   @return The smallest power of 2 that is no less than n.
*/
long nextpow2(long n){
	n--;
	for(size_t i=1; i<sizeof(long)*8; i<<=1){
		n=n|(n>>i);
	}
	return n+1;
}
/**
   Find the next even number suitable for FFT. Use radix of 2, 3, 5, 7.

   @param[in] n The input number.
   @return The smallest even number no less than n that only has factors of 2, 3, 5, and 7.
*/
long nextfftsize(long n){
	if(n==0) n=1;
	n=(n+1)/2*2;//make it a even number first
#define nradix 4
	const int radixs[nradix]={2,3,5,7};
	int selected[nradix];
	long n2;/*division*/
	long n3;/*accumulated value so far*/
	do{
		n2=n;
		n3=1;
		memset(selected, 0, nradix*sizeof(int));

		for(int irad=0; irad<nradix; ){
			int radix=radixs[irad];
			long ratio=n2/radix;
			if(ratio*radix==n2){/*no remainder*/
				selected[irad]=1;
				n2=ratio;
				n3*=radix;
			} else{
				irad++;
			}
		}
		/*
		  //Limit to mix of two radices. More will slow down fft.
		  int count=0;
		  for(int i=0; i<nradix; i++){
		  count+=selected[i];
		  }
		  if(count>2){
		  n2=n;
		  }*/
		/*If there is remainder not divisble by the radix. Increase n2 by 2 and test again.*/
		n+=2;
	} while(n2>1||(n3&1)==1);
	return n3;
}
/**
   Compute integer log2 of n, which must be a power of 2.

   @param[in] n The input number. Must be a power of 2.
   @return m so that pow(2,m)==n.
*/
unsigned long ilog2(unsigned long n){/*find m so that pow(2,m)==n. */
	assert((n&(n-1))==0);
	unsigned long m=-1;
	for(;n;n>>=1){
		m++;
	}
	return m;
}
/**
   Find the minimum of f(param, x) in the interval [x1, x4] using golden section
   search. Stops when the interval is smaller than tau relative to |x1|+|x4|.

   @param[in] f The function to minimize.
   @param[in] param Parameter passed to f.
   @param[in] x1 Lower end of the interval.
   @param[in] x4 Upper end of the interval.
   @param[in] tau Relative tolerance.
   @return The abscissa of the minimum.
*/
real golden_section_search(golden_section_fun f, void* param, real x1, real x4, real tau){
	static real resphi=0.381966011250105;/*2-0.5*(1+sqrt(5)); */
	real x2=(x4-x1)*resphi+x1;
	real f2=f(param, x2);
	real x3, f3;
	/*stop searching. */
#undef DBG_GF
	do{
		x3=(x4-x2)*resphi+x2;
		f3=f(param, x3);
#ifdef DBG_GF
		real f1=f(param, x1);
		real f4=f(param, x4);
		info("x=%.4g, %.4g, %.4g, %.4g\n", x1, x2, x3, x4);
		info("f=%.4g, %.4g, %.4g, %.4g\n", f1, f2, f3, f4);
#endif
		if(f3<f2){
			x1=x2;
			x2=x3;
#ifdef  DBG_GF
			f1=f2;
#endif
			f2=f3;
		} else{
			x4=x1;
			x1=x3;
#ifdef  DBG_GF
			f4=f1;
			f1=f3;
#endif
		}
	} while(fabs(x4-x1)>tau*(fabs(x1)+fabs(x4)));
	/*do not return x1 or x4 which may be in unstable region*/
	return f2<f3?x2:x3;
}

/**
   Force MKL to treat CPU as Intel
   https://danieldk.eu/Posts/2020-08-31-MKL-Zen.html
   For dsvd_inv of 2714x2714 array, it reduced the timing from 2 to 1.4 s

   @return Always 1.
*/
int mkl_serv_intel_cpu_true(){
	//dbg("mkl_serv_intel_cpu_true is called\n");
	return 1;
}
/**
   Wrap the index for dataset with total of n frames for continuity. For example, if n is 4, the result is 
   0 1 2 3 2 1 0 1 2 3 2 1 0 ...

   @param[in] index Index to wrap. May be negative.
   @param[in] n Total number of frames.
   @return Wrapped index between 0 and n-1. 0 if n<2.
*/
long wrap_seq(long index, long n){
	if(n<2) return 0;
	long m=n*2-2;
	index=(index%m+m)%m;
	if(index>=n) index=m-index;
	return index;
}
/**
   wrap val to between low and high
   Notice the difference between remainder() and fmod().
   remainder(a,b) wraps a to [-b/2, b/2)
   fmod(a,b) wraps a to [-b,b)

   @param[in] val Value to wrap.
   @param[in] low Lower bound.
   @param[in] high Upper bound.
   @return val wrapped to [low, high] (centered at (low+high)/2) where range=|high-low|; low if low==high.
*/
real wrap2range(real val, real low, real high){
	if(low==high){
		return low;
	}
	real med=0.5*(low+high);
	real range=fabs(high-low);
	return med+remainder(val-med, range);
}
/**
   compute p-chip interpolation weighting
   See https://en.wikipedia.org/wiki/Cubic_Hermite_spline

   @param[in] i index into p[], p[i] with i from -1 to 2
   @param[in] u fractional distance from i. between [0,1)
   @return the weighting function
*/
real pchip_wt(int i, float u){
	if(i<-1||i>2||u<0||u>1){
		error("Invalid i=%d, u=%g\n", i, u);
		return 0;
	}
	real ans=0;
	switch(i){
	case -1:
		ans=0.5*(u*u*(2-u)-u); break;
	case 0:
		ans=0.5*(u*u*(3*u-5)+2); break;
	case 1:
		ans=0.5*(u*u*(4-3*u)+u); break;
	case 2:
		ans=0.5*(u*u*(u-1)); break;
	}
	return ans;
}
