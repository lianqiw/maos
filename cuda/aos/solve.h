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
#ifndef AOS_CUDA_SOLVE_H
#define AOS_CUDA_SOLVE_H
#include "../math/cumath.h"
#include "pcg.h"

class cusolve_r{/*Interface for RHS*/
public:
    virtual void R(curcell &xout, Real beta, curcell &xin, Real alpha, stream_t &stream)=0;
    virtual void Rt(curcell &xout, Real beta, const curcell &xin, Real alpha, stream_t &stream)=0;
    virtual ~cusolve_r(){}
};

class cusolve_l{/*Interface for LHS*/
public:
    virtual Real solve(curcell &xout, const curcell &xin, stream_t &stream)=0;
    virtual ~cusolve_l(){}
};

class cusolve_cgpre{/*Interface for preconditioner*/
public:
    virtual void Pre(curcell &xout, const curcell &xin, stream_t &stream)=0;
    void operator()(curcell &xout, const curcell &xin, stream_t &stream){
	Pre(xout, xin, stream);
    }
    virtual ~cusolve_cgpre(){}
};

class cusolve_cg:public cusolve_l,nonCopyable{/*Implementes LHS with cg algorithm*/
    int maxit;       //number of iterations
    int cgwarm;//warm restart when first_run is 0.
    int first_run;   //indicate first run to temporarily use cold start rather than warm-restart
    cgtmp_t cgtmp;
    int id;
    static int counter;
public:
    cusolve_cgpre *precond;
    cusolve_cg(int _maxit=0, int _cgwarm=0):maxit(_maxit), cgwarm(_cgwarm), first_run(_cgwarm?0:0), precond(0){
        id=counter; counter++;
    }
    ~cusolve_cg(){
    	delete precond;
    }
    /*Left hand side forward operaton*/
    virtual void L(curcell &xout, Real beta, const curcell &xin, Real alpha, stream_t &stream)=0;
    void operator()(curcell &xout, Real beta, const curcell &xin, Real alpha, stream_t &stream){
	    L(xout, beta, xin, alpha, stream);
    }
    virtual Real solve(curcell &xout, const curcell &xin, stream_t &stream);
    /*Replay repeated solves with the same arguments in a CUDA graph (see pcg()).*/
    void set_graph(int flag){
        cgtmp.use_graph=flag;
    }
    /*Drop the captured graph: call when the operators change (not only the
      values in their arrays), e.g., replaced arrays or kernel arguments.*/
    void graph_reset(){
        pcg_graph_free(cgtmp.graph);
        cgtmp.graph=0;
    }
    void Pre(curcell &xout, const curcell &xin, stream_t &stream){
	    if(precond){
	        (*precond)(xout, xin, stream);
	    }
    }
};

class cusolve_muv:public nonCopyable{
    cusp M;
	curmat Md;//use instead of M if dense
    curmat U;
    curmat V;
    curmat Vx;
    int nx, ny, *nxs, *nys;
 public:
    cusolve_muv():nx(0),ny(0),nxs(0),nys(0){};
    void init(const muv_t *in);
    ~cusolve_muv(){
	delete[] nxs;
	delete[] nys;
    }
    void Forward(curcell &out, Real beta, const curcell &in, Real alpha, stream_t &stream);
    void operator()(curcell &out, Real beta, const curcell &in, Real alpha, stream_t &stream){
	Forward(out, beta, in, alpha, stream);
    }
    void Trans(curcell &out, Real beta, const curcell &in, Real alpha, stream_t &stream);
};

class cusolve_sparse:public cusolve_r,public cusolve_cg{
protected:
    cusolve_muv CR, CL;
public:
    cusolve_sparse(int _maxit, int _cgwarm, muv_t *_R, muv_t *_L);
    virtual void R(curcell &out, Real beta, 
		   curcell &xin, Real alpha, stream_t &stream){
	CR.Forward(out, beta, xin, alpha, stream);
    }
    virtual void L(curcell &out, Real beta, 
		   const curcell &xin, Real alpha, stream_t &stream){
	CL.Forward(out, beta, xin, alpha, stream);
    }
    virtual void Rt(curcell &out, Real beta, 
		    const curcell &xin, Real alpha, stream_t &stream){
	CR.Trans(out, beta, xin, alpha, stream);
    }
};

class cusolve_cbs:public cusolve_l,nonCopyable{
protected:
    const muv_t *A; //The CPU solver, used in single precision (see solve()).
    cusp Cl;      //Lower diagonal sparse matrix L. M=LL';
    cuimat Cp;//Permutation matrix.
    curmat Up;   //Low rank
    curmat Vp;   //Low rank
    curmat y;    //Temporary data.
    curmat Vr;   //Temporary data.
public:
    cusolve_cbs(const muv_t *_A);
    void chol_solve(Real *out, const Real *in,  stream_t &stream);
    virtual Real solve(curcell &xout, const curcell &xin, stream_t &stream);
};

class cusolve_mvm:public cusolve_l,nonCopyable{
    curmat M;
public:
    cusolve_mvm(dmat *_M);
    cusolve_mvm(curmat &_M){
	M=_M;
    }
    virtual Real solve(curcell &xout, const curcell &xin, stream_t &stream){
	if(!xout) xout=xin.New();
	curmv(xout.M()(), 0., M, xin.M()(), 'n', 1., stream);
	return 0;
    }
};
#endif
