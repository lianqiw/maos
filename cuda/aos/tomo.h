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
#ifndef AOS_CUDA_LIB_TOMO_H
#define AOS_CUDA_LIB_TOMO_H
#include "solve.h"
#include "prop_map.h"
#include "fdpcg.h"
/**
   \file cuda/aos/tomo.h
   Tomography operators in GPU, as tomo_R(), tomo_Rt(), and tomo_L() of
   aos/tomo.h, with the layers on square grids.
*/

typedef struct gpu_gp_t{
	int(*saptr)[2];//index in ploc for lower left corner of subaperture
	int* saind;//subaperture whose lower left corner is at each point of the grid, or -1
	Real* PTTF;
	Real* PLHS;//PTTF or PFF for the left hand side; NULL to skip.
	Real dsa;
	int nsa;
	short2* GPp;
	Real GPscale;
	int pos;
	int nxp, nyp;
	Real dxp, dyp;/*pmap dx*/
	Real oxp, oyp;/*pmap origin*/
	const Real(*neai)[3];
	//Must have empty constructor since the array may be in GPU memory.
	gpu_gp_t(){};
}gpu_gp_t;
struct lap_t{
	int nxps, nyps;
	Real l2c;
	int zzi;
	Real zzv;
};
/**
   Tomography in GPU, made from the inputs of the CPU operators (tomo_op_t of
   aos/tomo.h, which must use ray tracing on square layer grids, xmap, and the
   laplacian regularization L2 of laplacian_map()) and the subaperture
   locations of each WFS. The gradient operator GP of a WFS aligned with its
   subapertures is applied without the sparse matrix. The modes removed from
   the gradients (TTF) must be the tip/tilt (and focus) of the subapertures;
   only their projectors PTTF (and PTTF_LHS) are used. The data shared by WFS
   (the same GP, NEA, or saloc) are copied once.
*/
class cutomo_t:public cusolve_r, public cusolve_cg{
	cugrid_t pmap;     /**<Grid of the WFS OPD*/
	cugridcell xmap;   /**<Grid of each layer, with the wind velocity for prediction*/
	int npsr=0;        /**<Number of layers*/
	Array<long> xnx;   /**<Size of each layer along x*/
	Array<long> xny;   /**<Size of each layer along y*/
	Array<long> ngrad; /**<Number of gradients of each WFS*/
	curmat wfsrot;
	/*Temporary data*/
	curcell opdwfs;
	curcell opdwfs2;
	curcell grad;
	curmat ttf;
	cupart_t ttfpart;//partial sums of ttf

	/*Configuration data*/
	curcell neai;
	curcell PTTF;  /**< Global tip/tilt and optionally focus*/
	curcell PLHS;  /**<Projector of the modes removed in L (PTTF_LHS)*/
	NumCell<int, Gpu> saptr;
	NumCell<int, Gpu> saind;//see gpu_gp_t
	NumCell<short2, Gpu> GPp;
	Array<Real> GPscale;
	cuspcell GP;
	int rhs_nttf=0;		/**<Number of modes in TTF projection (2 for TT only and 3 with focus)*/
	int lhs_nttf=0;   /**<LHS flag for L(). =0 or nttf*/
	int nwfs=0;
	map2map hx;
	Array<gpu_gp_t, Gpu>gpdata;
	Array<lap_t, Gpu> lap;

	void do_gp(curcell& grad, const curcell& opdwfs, int ptt, int lhs, stream_t& stream);
	void do_gpt(curcell& opdwfs, curcell& grad, int ptt, stream_t& stream);
public:
	cutomo_t(const tomo_op_t* op, const loccell* saloc, int maxit, int cgwarm);
	void update(const tomo_op_t* op);
	void update_fdpcg(fdpcg_t* fdpcg){
		graph_reset();
		dynamic_cast<cufdpcg_t*>(precond)->update(fdpcg);
	}
	int Npsr() const{ return npsr; }
	const long* Xnx() const{ return xnx(); }
	const long* Xny() const{ return xny(); }
	void HX(const curcell& xin, Real alpha, stream_t& stream);
	void HXT(curcell& xout, Real alpha, stream_t& stream);
	virtual void R(curcell& out, Real beta,
		curcell& xin, Real alpha, stream_t& stream);
	virtual void L(curcell& out, Real beta,
		const curcell& xin, Real alpha, stream_t& stream);
	virtual void Rt(curcell& out, Real beta,
		const curcell& xin, Real alpha, stream_t& stream);
	~cutomo_t(){}
};


#endif
