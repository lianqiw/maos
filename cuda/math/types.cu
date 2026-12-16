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
#include "types.h"
#include "copy.h"
//Only specialize valid convertors.
//cpu code defines real, comp, dmat, cmat for double or signle precision accourding to CPU_SINGLE
/**
   Wrap a CPU dmat as a host NumArray by weak reference (data is neither
   copied nor freed). Empty if A is empty.

   @param[in] A CPU matrix. Must outlive this array.
*/
template <>
NumArray<real>::NumArray(const dmat *A){
	if(PN(A)){
		NumArray<real> temp(NX(A), NY(A), (real *)P(A), 0);//weak reference
		*this=temp;//move data over.
	}
}
/**
   Wrap a CPU cmat as a host NumArray by weak reference (data is neither
   copied nor freed). Empty if A is empty.

   @param[in] A CPU matrix. Must outlive this array.
*/
template <>
NumArray<comp>::NumArray(const cmat *A){
	if(PN(A)){
		NumArray<comp> temp(NX(A), NY(A), (comp*)P(A), 0);//weak reference
		*this=temp;//move data over.
	}
}
//Single precision
/**
   Wrap a CPU smat as a host NumArray by weak reference (data is neither
   copied nor freed). Empty if A is empty.

   @param[in] A CPU matrix. Must outlive this array.
*/
template <>
NumArray<float>::NumArray(const smat *A){
	if(PN(A)){
		NumArray<float> temp(NX(A), NY(A), (float *)P(A), 0);//weak reference
		*this=temp;//move data over.
	}
}
/**
   Wrap a CPU zmat as a host NumArray by weak reference (data is neither
   copied nor freed). Empty if A is empty.

   @param[in] A CPU matrix. Must outlive this array.
*/
template <>
NumArray<fcomplex>::NumArray(const zmat *A){
	if(PN(A)){
		NumArray<fcomplex> temp(NX(A), NY(A), (fcomplex *)P(A), 0);//weak reference
		*this=temp;//move data over.
	}
}
#if CUDA_VERSION>10000
/**
   @return CUDA data type of the elements: CUDA_R_32F.
*/
template <>
cudaDataType NumArray<float, Gpu>::dtype(){
	return CUDA_R_32F;
}
/**
   @return CUDA data type of the elements: CUDA_C_32F.
*/
template <>
cudaDataType NumArray<float2, Gpu>::dtype(){
	return CUDA_C_32F;
}
/**
   @return CUDA data type of the elements: CUDA_R_64F.
*/
template <>
cudaDataType NumArray<double, Gpu>::dtype(){
	return CUDA_R_64F;
}
/**
   @return CUDA data type of the elements: CUDA_C_64F.
*/
template <>
cudaDataType NumArray<double2, Gpu>::dtype(){
	return CUDA_C_64F;
}
#endif
/**
   Compute the 5 cubic spline influence function coefficients for inter-actuator
   coupling iac and copy them to GPU. Returns an empty array if iac is 0
   (linear influence function).

   @param[in] iac Inter-actuator coupling.
   @return The coefficients on GPU, or an empty array if iac is 0.
*/
curmat iac2cc(Real iac){
	if(iac){
		Real cc[5];
		Real cubicn=1.f/(1.f+2.f*iac);
		cc[0]=1.f*cubicn;
		cc[1]=(4.f*iac-2.5f)*cubicn;
		cc[2]=(1.5f-3.f*iac)*cubicn;
		cc[3]=(2.f*iac-0.5f)*cubicn;
		cc[4]=(0.5f-iac)*cubicn;
		curmat res(5, 1);
		cu_h2d(res(), cc, 5);
		return res;
	} else{
		return curmat();
	}
}
/**
   Copy loc_t to GPU as interleaved (x,y) pairs and record the sampling and
   the coordinate range.

   @param[in] in CPU loc. An empty object is created if NULL.
*/
culoc_t::culoc_t(const loc_t *in):dx(0), dy(0){
	if(in){
		dx=in->dx;
		dy=in->dy;
		{//Notice there is a transpose operation.
			Real2 *tmp=(Real2 *)malloc(in->nloc*sizeof(Real2));
			for(int iloc=0; iloc<in->nloc; iloc++){
				tmp[iloc][0]=(Real)in->locx[iloc];
				tmp[iloc][1]=(Real)in->locy[iloc];
			}
			cp2gpu(p, (Real *)tmp, 2, in->nloc);
			free(tmp);
		}	
		dvecmaxmin(in->locx, in->nloc, &xmax, &xmin);
		dvecmaxmin(in->locy, in->nloc, &ymax, &ymin);
	}
}
/**
   Convert a host dsp array to GPU sparse array, in CSC (for y+=A'*x and
   Pp()/Pi()/Px()), CSR (for y+=A*x), or both, optionally transposed. Index
   and value arrays are deduplicated if cu_dedup is set.

   @param[in] src_csc Source dsp in CSC. Nothing is done if NULL.
   @param[in] type What to store: TYPE_SP flags SP_CSC and/or SP_CSR.
   @param[in] transp 1: store the transpose of src_csc.
*/
cusp::cusp(const dsp* src_csc, int type, int transp){
	if(!src_csc) return;
	if(!(type&(SP_CSC|SP_CSR))){
		error("type=%d should have SP_CSC and/or SP_CSR\n", type);
	}
	dsp* src_trans=transp?dsptrans(src_csc):NULL;
	const dsp* src=transp?src_trans:src_csc;//A in CSC
	ref=new cusp_ref;
	ref->nx=src->nx;
	ref->ny=src->ny;
	ref->nzmax=src->pp[src->ny];
	ref->type=type;
	ref->count=1;
	if(type&SP_CSC){
		cp2gpu_dedup(&ref->p, src->pp, src->ny+1, 1);
		cp2gpu_dedup(&ref->i, src->pi, ref->nzmax, 1);
		cp2gpu_dedup(&ref->x, src->px, ref->nzmax, 1);
	}
	if(type&SP_CSR){
		dsp* srct=dsptrans(src);//The CSC of A' is the CSR of A
		cp2gpu_dedup(&ref->pt, srct->pp, srct->ny+1, 1);
		cp2gpu_dedup(&ref->it, srct->pi, ref->nzmax, 1);
		cp2gpu_dedup(&ref->xt, srct->px, ref->nzmax, 1);
		dspfree(srct);
	}
	dspfree(src_trans);
#if CUDA_VERSION >= 10000
	if(type&SP_CSR){//A in CSR: nx rows
		DO(cusparseCreateCsr(&ref->desc[0], ref->nx, ref->ny, ref->nzmax, ref->pt, ref->it, ref->xt, CUSPARSE_INDEX, CUSPARSE_INDEX, CUSPARSE_INDEX_BASE_ZERO, CUDA_R));
	}
	if(type&SP_CSC){//A' in CSR: ny rows
		DO(cusparseCreateCsr(&ref->desc[1], ref->ny, ref->nx, ref->nzmax, ref->p, ref->i, ref->x, CUSPARSE_INDEX, CUSPARSE_INDEX, CUSPARSE_INDEX_BASE_ZERO, CUDA_R));
	}
#endif
}
