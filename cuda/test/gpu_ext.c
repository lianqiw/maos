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
   \file gpu_ext.c

   Compare the GPU versions of svd, svd_pow, gemm, and fft2 that the math
   routines use for large arrays (math/gpu_ext.h, enabled by gpu_ext_enable())
   with the CPU. Returns 77 (skipped) if no GPU is available.
*/
#include "../math/gpu_math.h"
/**
   Print the relative difference and count a failure if it exceeds tol.
*/
static int compare(const char *name, real err, real tol){
	info("%-10s error %.2e (tolerance %.0e)\n", name, err, tol);
	return err<tol?0:1;
}
/**
   Run the tests.

   @return 0 if all passed, 77 if no GPU is available, otherwise 1.
*/
int main(void){
	if(!gpu_ext_enable(1)){
		info("No GPU is available. Skipped.\n");
		return 77;
	}
	rand_t rstat;
	seed_rand(&rstat, 1);
	int nfail=0;
	const real tol=CPU_SINGLE?3e-4:1e-4;//single precision in GPU (and in CPU with --disable-double)
	/*gemm: above the size of 500x500x100*/
	dmat *A=dnew(600, 600), *B=dnew(600, 200);
	drandn(A, 1, &rstat);
	drandn(B, 1, &rstat);
	dmat *C=NULL, *C2=NULL;
	gpu_ext_enable(0);
	dmm(&C, 0, A, B, "nn", 1);
	gpu_ext_enable(1);
	dmm(&C2, 0, A, B, "nn", 1);
	nfail+=compare("dmm", dreldiff(C, C2), tol);
	/*svd: the singular values (the vectors have arbitrary signs)*/
	daddI(A, 60);
	dmat *U=NULL, *S=NULL, *Vt=NULL, *U2=NULL, *S2=NULL, *Vt2=NULL;
	gpu_ext_enable(0);
	dsvd(&U, &S, &Vt, A);
	gpu_ext_enable(1);
	dsvd(&U2, &S2, &Vt2, A);
	nfail+=compare("dsvd", dreldiff(S, S2), tol);
	/*svd_pow: the inverse*/
	dmat *Ai=ddup(A), *Ai2=ddup(A);
	gpu_ext_enable(0);
	dsvd_pow(Ai, -1);
	gpu_ext_enable(1);
	dsvd_pow(Ai2, -1);
	nfail+=compare("dsvd_pow", dreldiff(Ai, Ai2), tol);
	/*fft2: above 1024 rows, forward and backward*/
	cmat *F=cnew(1040, 16);
	for(long i=0; i<PN(F); i++){
		P(F, i)=COMPLEX(randn(&rstat), randn(&rstat));
	}
	for(int dir=-1; dir<=1; dir+=2){
		cmat *F1=cdup(F), *F2=cdup(F);
		gpu_ext_enable(0);
		cfft2(F1, dir);
		gpu_ext_enable(1);
		cfft2(F2, dir);
		nfail+=compare(dir<0?"cfft2 -1":"cfft2 1", creal(creldiff(F1, F2)), tol);
		cfree(F1); cfree(F2);
	}
	gpu_ext_enable(0);
	cfree(F);
	dfree(A); dfree(B); dfree(C); dfree(C2);
	dfree(U); dfree(S); dfree(Vt); dfree(U2); dfree(S2); dfree(Vt2);
	dfree(Ai); dfree(Ai2);
	return nfail?1:0;
}
