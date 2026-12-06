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
#ifndef AOS_CUDA_WFS_H
#define AOS_CUDA_WFS_H
#include <cufft.h>
#include "../math/cumath.h"
#include "gpu_sim.h"
#include "../lib/pywfs.h"
#include "../lib/shwfs.h"
#define RAND_THREAD 32 //how many subapertures per block
struct cullt_t{
	cupts_t pts;
	culoc_t loc;
};
typedef struct cupowfs_t{
	cupts_t pts;       /**<location of lower left OPD point in each sa*/
	culoc_t loc;       /**<location of OPD points. for reconstruction purpose only.*/
	cusp hpetal;       /**<Mapping from petal piston to OPD on loc (powfs_t.hpetal)*/
	cusp hseg;         /**<Mapping from segment piston/tip/tilt to OPD on loc (powfs_t.hseg)*/
	NumCell<int, Gpu>embed;    /**<embed for field stop computation*/
	Array<int> nembed; /**<grid dimension for embed*/
	curcell fieldstop; /**<mask for field stop computation*/
	cullt_t llt;       /**<Laser launch telescope*/
	curcell saa;
	curmat pixoffx;
	curmat pixoffy;
}cupowfs_t;
/**For matched filter update*/
class Dither_t{
	int      imc;
	curcell imb;
	curcell imx;
	curcell imy;
public:
	Dither_t():imc(0){}
	Dither_t(int nsa, int pixpsax, int pixpsay, int xy);
	void acc(dither_t* dither, curcell& ints, Real cs, Real ss, int nstat, cudaStream_t stream);
	void acc_i0(dither_t *dither, curcell &ints, int nstat, cudaStream_t stream);
};
class cuwfs_t{//one for each WFS.
public:
	stream_t stream;
	Array<stream_t> streams;
	cupowfs_t* powfs;
	Array<culoc_t> loc_dm;  /**<Grid for ray tracing from DM to WFS*/
	culoc_t loc_tel;  /**<Grid for ray tracing from Telescope to WFS*/
	cusp GS0;         /**<For gtilt. is GS0t in col major */
	curmat imcc;     /**<size is 9*nsa*/
	curmat neasim;     /**<The noise equivalent angles for each subaperture.*/
	curmat  amp;        /**<Amplitude map*/
	cufftHandle plan_fs;   /**<FFTW plan for fieldstop*/
	curmat qe;        /**<See powfs.qe*/
	curmat srot;      /**<angle to rotate PSF/OTF*/
	curmat bkgrnd2;   /**<background as an image*/
	curmat bkgrnd2c;  /**<calibration of background to subtract.*/
	/*For LLT */
	curmat lltncpa;    /**<NCPA for llt*/
	curmat lltimcc;      /**<size of 9x1*/
	curmat lltamp;
	int msa;            /**<Number of subapertures in each batch (matched filter)*/
	curmat opdadd;     /**<The ncpa and surface aberration.*/
	/*For random number of this wfs. */
	struct curandStateXORWOW* custat;
	int     custatb;/*allocated block */
	int     custatt;/*allocated thread */
	/*Run time data that changes */
	curmat phiout;
	curmat gradacc;    /**<For accumulating grads*/
	curmat gradcalc;   /**<For outputing grads*/
	curmat lltopd;
	Array<Real, Pinned> lltg; //pinned memory.
	cushwfs_t *shwfs;   /**<Physical optics images (cuda/lib), uses stream*/
	curcell ints;       /**<For accumulating subaperture image.*/
	curcell pistatout;  /**<For output pistatout*/
	curcell intsout;    /**<For output time averaged subaperture iamges*/
	cuccell wvfout;
	/*For matched filter update*/
	Dither_t dither;
	cupywfs_t *pywfs;   /**<Pyramid WFS (cuda/lib), uses stream*/
	cuwfs_t():powfs(0), msa(0), custat(0), custatb(0), custatt(0), shwfs(0), pywfs(0){}
	~cuwfs_t(){ delete shwfs; delete pywfs; }
};

void wfsints(sim_t* simu, Real* phiout, curmat& gradref, int iwfs, int isim);

void cuztilt(Real* restrict g, Real* restrict opd,
	const int nsa, const Real dx, const int nx, Real* imcc,
	const Real(*orig)[2], const Real* restrict amp, Real alpha, cudaStream_t stream);
__global__ void cpcenter_do(Comp* restrict out, int noutx, int nouty,
	const Comp* restrict in, int ninx, int niny);
//dsp *gpu_pywfs_mkg(const parms_t *parms, const powfs_t *powfs, loc_t *aloc, int iwfs, int idm);
#endif
