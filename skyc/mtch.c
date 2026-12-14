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
#include "skyc.h"
#include "mtch.h"
/**
   \file skyc/mtch.c
   Routings regarding matched filter computation.
*/
/**
   Compute pixel intensity i0, and gradient of pixel intensity gx, gy from the
   PSF with dtf_otf2i0g(). The results are accumulated into i0, gx, gy.

   @param[in,out] i0 Pixel intensity, accumulated.
   @param[in,out] gx Gradient of pixel intensity along x, accumulated. Used only if deriv is set.
   @param[in,out] gy Gradient of pixel intensity along y, accumulated. Used only if deriv is set.
   @param[in] psf PSF with peak in the corner.
   @param[in] dtf Detector transfer function (mkdtf()).
   @param[in] deriv Whether to compute gx and gy.
*/
void psf2i0gxgy(dmat* i0, dmat* gx, dmat* gy, const dmat* psf, const dtf_t* dtf, int deriv){
	cmat* otf=NULL;
	ccp_real(&otf, psf);//loaded psf has peak in corner
	cfft2i(otf, -1);//turn to OTF, peak in corner.
	ccwmd(otf, P(dtf->nominal, 0));//apply pixel transfer function
	dtf_otf2i0g(i0, deriv?gx:NULL, deriv?gy:NULL, dtf, 0, 0, otf, 0, 1);
	cfree(otf);
}
