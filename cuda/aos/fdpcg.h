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
#ifndef AOS_CUDA_FDPCG_H
#define AOS_CUDA_FDPCG_H
#include "solve.h"

typedef struct cufdpcg_data_t{
    int nx;
    int ny;
    Real scale;
}cufdpcg_data_t;
class cufdpcg_t:public cusolve_cgpre,nonCopyable{
    int npsr;          /**<number of layers*/
    Array<long> xnx;   /**<size of the grid of each layer along x*/
    Array<long> xny;   /**<size of the grid of each layer along y*/
    cuimat perm;   /**<permutation vector for fdpcg*/
    cuccell Mb;  /**<The main fdpcg block matrix*/
    Array<cuplan_t> fft;
    Array<cuplan_t> ffti;
    int      fftnc;/*total number of ffts*/
    Array<int> fftips;/*starting ips for each fft.*/
    cuccell xhat1, xhat2;
    int nb, bs, nby, nbz; 
    int scale;
    Array<cufdpcg_data_t,Gpu> fddata;
public:
    virtual ~cufdpcg_t(){
        for(long ic=0; ic<fft.N(); ic++){
            cu_fft_free(fft[ic]);
            cu_fft_free(ffti[ic]);
        }
    }
    cufdpcg_t(fdpcg_t *fdpcg, int npsr, const long *xnx, const long *xny);
    void update(fdpcg_t *fdpcg);
    void Pre(curcell &xout, const curcell &xin, stream_t &stream);
};

#endif
