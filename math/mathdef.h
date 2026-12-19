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
   \file mathdef.h

   Includes macro definitions for all types.
*/
#ifndef AOS_MATH_MATHDEF_H
#define AOS_MATH_MATHDEF_H
#include "../sys/sys.h"
#include "type.h"
#include "dmath.h"
#include "cmath.h"
#include "smath.h"
#include "zmath.h"
#include "lmath.h"
#include "imath.h"

#include "cell.h"
#include "cellbin.h"
#include "zfarr.h"
#include "mathmisc.h"
#include "random.h"

void fft_threads(long nx, long ny);
/*
#define dnew(nx, ny) (funtrace_set,dnew_do(nx,ny,NULL,0));funtrace_unset
#define snew(nx, ny) (funtrace_set,snew_do(nx,ny,NULL,0));funtrace_unset
#define znew(nx, ny) (funtrace_set,znew_do(nx,ny,NULL,0));funtrace_unset
#define cnew(nx, ny) (funtrace_set,cnew_do(nx,ny,NULL,0));funtrace_unset
#define lnew(nx, ny) (funtrace_set,lnew_do(nx,ny,NULL,0));funtrace_unset
*/
#define isempty(A) (!(A) || !(A)->nx || !(A)->ny)
#define DMAT(A) ((A)?(A)->dmat:(dmat*)0)
#define abs2(A)      ((A)*(A))
#define cabs2f(A)    (abs2(crealf(A))+abs2(cimagf(A)))
#define cabs2(A)     (abs2(creal(A))+abs2(cimag(A)))
/*Convenience macros for each type X (d, s, c, z, l, i, and the sparse ds, ss, cs, zs):
  Xfree(A), Xcellfree(A), Xcellfreearr(A,n) free and zero the pointer;
  Xcellnew, Xccellnew, Xcccellnew create cell arrays;
  Xread(fn), Xcellread(fn), Xccellread(fn), Xcccellread(fn) read a file and convert it to type X;
  Xcellreaddata(fp, header) reads a cell array from an open file.*/
#define dfree(A)     if(A){dfree_do(A);A=NULL;}
#define dcellfree(A) if(A){cellfree_do(A);A=NULL;}
#define dcellfreearr(A,n) if((A)&&(n)>0){for(int in=0; in<n; in++){dcellfree(A[in]);};free(A);A=NULL;}
#define dread(A...)    dmat_cast(readbin_id(M_REAL, 0, A))
#define dcellnew (dcell*)cellnew
#define dccellnew (dccell*)cellnew
#define dcccellnew (dcccell*)cellnew
#define dcellreaddata(fp, header) dcell_cast(readdata(fp, M_REAL, header))
#define dcellread(A...) (dcell*)readbin_id(M_REAL, 1, A)
#define dccellread(A...) (dccell*)readbin_id(M_REAL, 2, A)
#define dcccellread(A...) (dcccell*)readbin_id(M_REAL, 3, A)
#define sfree(A)     if(A){sfree_do(A);A=NULL;}
#define scellfree(A) if(A){cellfree_do(A);A=NULL;}
#define scellfreearr(A,n) if((A)&&(n)>0){for(int in=0; in<n; in++){scellfree(A[in]);};free(A);A=NULL;}
#define sread(A...)    smat_cast(readbin_id(M_FLT, 0, A))
#define scellnew (scell*)cellnew
#define sccellnew (sccell*)cellnew
#define scccellnew (scccell*)cellnew
#define scellreaddata(fp, header) scell_cast(readdata(fp, M_FLT, header))
#define scellread(A...) (scell*)readbin_id(M_FLT, 1, A)
#define sccellread(A...) (sccell*)readbin_id(M_FLT, 2, A)
#define scccellread(A...) (scccell*)readbin_id(M_FLT, 3, A)
#define cfree(A)     if(A){cfree_do(A);A=NULL;}
#define ccellfree(A) if(A){cellfree_do(A);A=NULL;}
#define ccellfreearr(A,n) if((A)&&(n)>0){for(int in=0; in<n; in++){ccellfree(A[in]);};free(A);A=NULL;}
#define cread(A...)    cmat_cast(readbin_id(M_COMP, 0, A))
#define ccellnew (ccell*)cellnew
#define cccellnew (cccell*)cellnew
#define ccccellnew (ccccell*)cellnew
#define ccellreaddata(fp, header) ccell_cast(readdata(fp, M_COMP, header))
#define ccellread(A...) (ccell*)readbin_id(M_COMP, 1, A)
#define cccellread(A...) (cccell*)readbin_id(M_COMP, 2, A)
#define ccccellread(A...) (ccccell*)readbin_id(M_COMP, 3, A)
#define zfree(A)     if(A){zfree_do(A);A=NULL;}
#define zcellfree(A) if(A){cellfree_do(A);A=NULL;}
#define zcellfreearr(A,n) if((A)&&(n)>0){for(int in=0; in<n; in++){zcellfree(A[in]);};free(A);A=NULL;}
#define zread(A...)    zmat_cast(readbin_id(M_ZMP, 0, A))
#define zcellnew (zcell*)cellnew
#define zccellnew (zccell*)cellnew
#define zcccellnew (zcccell*)cellnew
#define zcellreaddata(fp, header) zcell_cast(readdata(fp, M_ZMP, header))
#define zcellread(A...) (zcell*)readbin_id(M_ZMP, 1, A)
#define zccellread(A...) (zccell*)readbin_id(M_ZMP, 2, A)
#define zcccellread(A...) (zcccell*)readbin_id(M_ZMP, 3, A)
#define lfree(A)     if(A){lfree_do(A);A=NULL;}
#define lcellfree(A) if(A){cellfree_do(A);A=NULL;}
#define lcellfreearr(A,n) if((A)&&(n)>0){for(int in=0; in<n; in++){lcellfree(A[in]);};free(A);A=NULL;}
#define lread(A...)    lmat_cast(readbin_id(M_LONG, 0, A))
#define lcellnew (lcell*)cellnew
#define lccellnew (lccell*)cellnew
#define lcccellnew (lcccell*)cellnew
#define lcellreaddata(fp, header) lcell_cast(readdata(fp, M_LONG, header))
#define lcellread(A...) (lcell*)readbin_id(M_LONG, 1, A)
#define lccellread(A...) (lccell*)readbin_id(M_LONG, 2, A)
#define lcccellread(A...) (lcccell*)readbin_id(M_LONG, 3, A)
#define ifree(A)     if(A){ifree_do(A);A=NULL;}
#define icellfree(A) if(A){cellfree_do(A);A=NULL;}
#define icellfreearr(A,n) if((A)&&(n)>0){for(int in=0; in<n; in++){icellfree(A[in]);};free(A);A=NULL;}
#define iread(A...)    imat_cast(readbin_id(M_INT, 0, A))
#define icellnew (icell*)cellnew
#define iccellnew (iccell*)cellnew
#define icccellnew (icccell*)cellnew
#define icellreaddata(fp, header) icell_cast(readdata(fp, M_INT, header))
#define icellread(A...) (icell*)readbin_id(M_INT, 1, A)
#define iccellread(A...) (iccell*)readbin_id(M_INT, 2, A)
#define icccellread(A...) (icccell*)readbin_id(M_INT, 3, A)
#define dspfree(A)      if(A){dspfree_do(A); A=NULL;}
#define dspcellfree(A)  if(A){cellfree_do(A); A=NULL;}
#define dspread(A...) dsp_cast(readbin_id(M_DSP, 0, A))
#define dspcellread(A...) dspcell_cast(readbin_id(M_DSP, 1, A))
#define dspcellnew (dspcell*)cellnew
#define sspfree(A)      if(A){sspfree_do(A); A=NULL;}
#define sspcellfree(A)  if(A){cellfree_do(A); A=NULL;}
#define sspread(A...) ssp_cast(readbin_id(M_SSP, 0, A))
#define sspcellread(A...) sspcell_cast(readbin_id(M_SSP, 1, A))
#define sspcellnew (sspcell*)cellnew
#define cspfree(A)      if(A){cspfree_do(A); A=NULL;}
#define cspcellfree(A)  if(A){cellfree_do(A); A=NULL;}
#define cspread(A...) csp_cast(readbin_id(M_CSP, 0, A))
#define cspcellread(A...) cspcell_cast(readbin_id(M_CSP, 1, A))
#define cspcellnew (cspcell*)cellnew
#define zspfree(A)      if(A){zspfree_do(A); A=NULL;}
#define zspcellfree(A)  if(A){cellfree_do(A); A=NULL;}
#define zspread(A...) zsp_cast(readbin_id(M_ZSP, 0, A))
#define zspcellread(A...) zspcell_cast(readbin_id(M_ZSP, 1, A))
#define zspcellnew (zspcell*)cellnew
#define dcellresize(A,nx,ny) cellresize(A,nx,ny)

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define TWOPI 6.28318530717958647692
#endif
