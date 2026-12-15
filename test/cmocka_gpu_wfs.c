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
   \file cmocka_gpu_wfs.c

   Compare the GPU WFS of aos/wfs_gpu.h (cuda/aos) with the CPU versions. Built
   with CUDA; the tests are skipped if no GPU is available.
*/
#include "../aos/aos.h"
#include "unittest.h"
/**
   Maximum absolute difference of a and b relative to the maximum absolute
   value of a.
*/
static real reldiff(const dmat *a, const dmat *b){
	if(!a||!b||PN(a)!=PN(b)) return INFINITY;
	real dmax=0, amax=0;
	for(long i=0; i<PN(a); i++){
		dmax=MAX(dmax, fabs(P(a, i)-P(b, i)));
		amax=MAX(amax, fabs(P(a, i)));
	}
	return amax>0?dmax/amax:dmax;
}
/**
   Pyramid WFS: intensities and gradients of several frames, and the
   interaction matrix of a few modes.
*/
static int test_pywfs(void){
	const real tol=1e-4;//the GPU uses single precision
	pywfs_cfg_t *pycfg=mycalloc(1, pywfs_cfg_t);
	pycfg->order=16;
	pycfg->siglev=1000;
	pycfg->D=2;
	pycfg->dx=1./32.;
	pycfg->wvl=dnew(1, 1); P(pycfg->wvl, 0)=0.7e-6;
	pywfs_t *pywfs=pywfs_new(pycfg, NULL, NULL, NULL);
	gpu_pywfs_t *cupywfs=gpu_pywfs_new(pywfs, 0);
	if(!cupywfs){
		pywfs_free(pywfs);
		pywfs_cfg_free(pycfg);
		return 77;
	}
	const loc_t *loc=pywfs->locfft->loc;
	const int nframe=3;
	dmat *opd=dnew(loc->nloc, nframe);
	for(long i=0; i<loc->nloc; i++){
		const real x=loc->locx[i], y=loc->locy[i];
		P(opd, i, 0)=50e-9*x;
		P(opd, i, 1)=30e-9*(x*x-y*y)+20e-9*y;
		P(opd, i, 2)=40e-9*(2*(x*x+y*y)-1)-10e-9*x*y;
	}
	dmat *ints_gpu=NULL, *grad_gpu=NULL;
	gpu_pywfs_ints(&ints_gpu, cupywfs, opd, pycfg->siglev);
	gpu_pywfs_grad(&grad_gpu, cupywfs, ints_gpu);
	const long nsa=NX(ints_gpu);
	const int nside=pycfg->nside;
	const long ng=NX(grad_gpu);
	int nfail=0;
	for(int iframe=0; iframe<nframe; iframe++){
		dmat *opdi=drefcols(opd, iframe, 1);
		dmat *ints=NULL, *grad=NULL;
		pywfs_ints(&ints, pywfs, opdi, pycfg->siglev);
		pywfs_grad(&grad, pywfs, ints);
		dmat *intsi=drefcols(ints_gpu, iframe*nside, nside);
		dmat *gradi=drefcols(grad_gpu, iframe, 1);
		real eints=reldiff(ints, intsi);
		real egrad=reldiff(grad, gradi);
		info("pywfs frame %d: ints %ldx%ld error %.2e, grad %ld error %.2e\n", iframe, nsa, NY(ints), eints, ng, egrad);
		if(!(eints<tol&&egrad<tol)) nfail++;
		dfree(opdi); dfree(ints); dfree(grad); dfree(intsi); dfree(gradi);
	}
	/*Interaction matrix of tip, tilt, and astigmatism defined on an actuator
	  grid that extends beyond the pupil, as in maos. The CPU reference is
	  computed here as in pywfs_mkg(), which caches its result in a file.*/
	loc_t *aloc=mkannloc(2.5, 0, 0.125, 0);
	dmat *mod=dnew(aloc->nloc, 3);
	for(long i=0; i<aloc->nloc; i++){
		P(mod, i, 0)=aloc->locx[i];
		P(mod, i, 1)=aloc->locy[i];
		P(mod, i, 2)=aloc->locx[i]*aloc->locy[i];
	}
	dmat *gg_gpu=gpu_pywfs_mkg(cupywfs, aloc, NULL, mod, 0, 0);
	dmat *gg=dnew(nsa*2, NY(mod));
	{
		dmat *opd0=dnew(loc->nloc, 1);
		dmat *ints=NULL, *grad0=NULL;
		pywfs_ints(&ints, pywfs, opd0, pycfg->siglev);
		pywfs_grad(&grad0, pywfs, ints);
		for(int imod=0; imod<NY(mod); imod++){
			dmat *modi=drefcols(mod, imod, 1);
			real tmax, tmin;
			dmaxmin(modi, &tmax, &tmin);
			const real poke=pycfg->poke/(tmax-tmin);
			dmat *opdi=dnew(loc->nloc, 1);
			prop(ADDR((propdata_t){.locin=aloc, .phiin=P(modi), .locout=loc, .phiout=P(opdi), .alpha=poke, .hs=pycfg->hs}));
			dzero(ints);
			pywfs_ints(&ints, pywfs, opdi, pycfg->siglev);
			dmat *gradi=drefcols(gg, imod, 1);
			pywfs_grad(&gradi, pywfs, ints);
			dadd(&gradi, 1, grad0, -1);
			dscale(gradi, 1./poke);
			dfree(gradi); dfree(opdi); dfree(modi);
		}
		dfree(opd0); dfree(ints); dfree(grad0);
	}
	real emkg=reldiff(gg, gg_gpu);
	info("pywfs mkg: %ldx%ld error %.2e\n", NX(gg), NY(gg), emkg);
	if(!(emkg<1e-3)) nfail++;//finite difference of single precision gradients
	/*pywfs_mkg() (not cached for a few modes) computes in CPU, or in GPU with pywfs->gpu*/
	dmat *gg_cpu2=pywfs_mkg(pywfs, aloc, NULL, mod, NULL, 0, 0);
	pywfs->gpu=cupywfs;
	dmat *gg_gpu2=pywfs_mkg(pywfs, aloc, NULL, mod, NULL, 0, 0);
	pywfs->gpu=NULL;
	real ecpu2=reldiff(gg, gg_cpu2), egpu2=reldiff(gg_gpu, gg_gpu2);
	info("pywfs_mkg: CPU error %.2e, with pywfs->gpu error from GPU %.2e\n", ecpu2, egpu2);
	if(!(ecpu2<(CPU_SINGLE?1e-3:1e-6))) nfail++;//the same computation in a different order
	if(!(egpu2<1e-6)) nfail++;
	dfree(gg_cpu2); dfree(gg_gpu2);
	dfree(gg); dfree(gg_gpu); dfree(mod); locfree(aloc);
	dfree(opd); dfree(ints_gpu); dfree(grad_gpu);
	gpu_pywfs_free(cupywfs);
	pywfs_free(pywfs);
	pywfs_cfg_free(pycfg);
	return nfail;
}
/**
   Maximum relative difference of two cells of the same layout.
*/
static real reldiffcell(const dcell *a, const dcell *b){
	if(!a||!b||PN(a)!=PN(b)) return INFINITY;
	real dmax=0, amax=0;
	for(long i=0; i<PN(a); i++){
		const dmat *ai=P(a, i), *bi=P(b, i);
		if(!ai||!bi||PN(ai)!=PN(bi)) return INFINITY;
		for(long j=0; j<PN(ai); j++){
			dmax=MAX(dmax, fabs(P(ai, j)-P(bi, j)));
			amax=MAX(amax, fabs(P(ai, j)));
		}
	}
	return amax>0?dmax/amax:dmax;
}
/**
   CPU images of one frame (OPD column iframe of opd).
*/
static dcell *shwfs_ints_cpu(const shwfs_ints_cfg_t *cfg0, const dmat *opd, int iframe, shwfs_ints_work_t *work){
	shwfs_ints_cfg_t cfg=*cfg0;
	dmat *opdi=drefcols(opd, iframe, 1);
	cfg.opd=opdi;
	const long nsa=cfg.lenslet->pts->nsa;
	dcell *ints=dcellnew_same(nsa, 1, cfg.det->pixpsax, cfg.det->pixpsay);
	shwfs_ints(ints, NULL, NULL, &cfg, 0, nsa, work);
	dfree(opdi);
	return ints;
}
/**
   The images of frame iframe of ints (as gpu_shwfs_ints() and
   shwfs_ints_frames() make them) as a cell of each subaperture, which
   references the data.
*/
static dcell *ints_frame(const dmat *ints, long iframe, long nsa, int nx, int ny){
	dcell *out=dcellnew(nsa, 1);
	for(long isa=0; isa<nsa; isa++){
		P(out, isa)=dnew_do(nx, ny, (real *)PCOL(ints, iframe)+isa*nx*ny, 0);
	}
	return out;
}
/**
   Shack-Hartmann WFS: images of two frames, and CoG and matched filter
   gradients.
*/
static int test_shwfs(void){
	const real tol=1e-4;//the GPU uses single precision
	const real dsa=0.5, pixtheta=0.5/206265.;
	loc_t *saloc=shwfs_saloc(8, dsa, 0, 0, 0);
	shwfs_lenslet_t lenslet={.pts=shwfs_pts(saloc, dsa, dsa/16), .areascale=1};
	const pts_t *pts=lenslet.pts;
	const long nsa=pts->nsa, nopd=nsa*pts->nxsa*pts->nxsa;
	dmat *amp=dnew(nopd, 1); dset(amp, 1);
	dmat *wvl=dnew(1, 1); P(wvl, 0)=0.7e-6;
	dmat *wvlwts=dnew(1, 1); P(wvlwts, 0)=1;
	shwfs_det_cfg_t detcfg={.pts=pts, .wvl=wvl, .pixpsax=8, .pixpsay=8, .pixthetax=pixtheta, .pixthetay=pixtheta, .pixblur=0.3};
	shwfs_det_t *det=shwfs_det_new(&detcfg);
	gpu_shwfs_t *cushwfs=gpu_shwfs_new(&lenslet, det, NULL, amp, 0, 0);
	if(!cushwfs){
		shwfs_det_free(det); ptsfree(lenslet.pts); locfree(saloc); dfree(amp); dfree(wvl); dfree(wvlwts);
		return 77;
	}
	const real siglev=1000;
	/*OPD: two frames with tip/tilt and astigmatism; three more for the derivatives of i0*/
	dmat *opd=dnew(nopd, 5);
	const real dtt=0.1*pixtheta;
	for(long isa=0; isa<nsa; isa++){
		for(long iy=0; iy<pts->nxsa; iy++){
			for(long ix=0; ix<pts->nxsa; ix++){
				const long i=(isa*pts->nxsa+iy)*pts->nxsa+ix;
				const real x=pts->origx[isa]+ix*pts->dx, y=pts->origy[isa]+iy*pts->dx;
				P(opd, i, 0)=0.3*pixtheta*x-0.2*pixtheta*y;
				P(opd, i, 1)=50e-9*(x*x-y*y)+0.1*pixtheta*y;
				P(opd, i, 3)=dtt*x;
				P(opd, i, 4)=dtt*y;
			}
		}
	}
	dmat *ints_gpu=NULL;
	gpu_shwfs_ints(&ints_gpu, cushwfs, opd, NULL, 0, siglev, wvlwts);
	shwfs_ints_cfg_t cfg={.lenslet=&lenslet, .amp=amp, .det=det, .siglev=siglev, .wvlwts=wvlwts};
	shwfs_ints_work_t *work=shwfs_ints_work_new();
	int nfail=0;
	dcell *ints_cpu[5];
	for(int iframe=0; iframe<5; iframe++){
		ints_cpu[iframe]=shwfs_ints_cpu(&cfg, opd, iframe, work);
		dcell *gpui=ints_frame(ints_gpu, iframe, nsa, 8, 8);
		const real eints=reldiffcell(ints_cpu[iframe], gpui);
		info("shwfs frame %d: ints error %.2e\n", iframe, eints);
		if(!(eints<tol)) nfail++;
		dcellfree(gpui);
	}
	/*model for the matched filter: i0 and its derivatives along x and y*/
	dcell *gx=dcelldup(ints_cpu[3]), *gy=dcelldup(ints_cpu[4]);
	dcelladd(&gx, 1./dtt, ints_cpu[2], -1./dtt);
	dcelladd(&gy, 1./dtt, ints_cpu[2], -1./dtt);
	shwfs_model_t model={0};
	mtch_cell(&model.mtche, NULL, &model.i0sum, &model.i0sumsum, ints_cpu[2], gx, gy, det, 1, 0, 1);
	model.i0=ints_cpu[2];//for correlation (borrowed)
	dmat *saa=shwfs_saa(amp, pts->nxsa*pts->nxsa);
	const int types[3]={PTYPE_COG, PTYPE_MF, PTYPE_CORR};
	const char *tname[3]={"cog", "mtche", "corr"};
	for(int it=0; it<3; it++){
		shwfs_grad_cfg_t gcfg={.type=types[it], .saa=saa, .det=det, .model=&model, .sigmatch=1, .siglev=siglev};
		dmat *grad_gpu=NULL;
		gpu_shwfs_grad(&grad_gpu, cushwfs, ints_gpu, &gcfg);
		for(int iframe=0; iframe<2; iframe++){
			dcell *gpui=ints_frame(ints_gpu, iframe, nsa, 8, 8);
			dmat *grad=NULL;
			shwfs_grad(&grad, gpui, &gcfg);
			dmat *gradi=drefcols(grad_gpu, iframe, 1);
			const real egrad=reldiff(grad, gradi);
			info("shwfs %s frame %d: grad error %.2e\n", tname[it], iframe, egrad);
			if(!(egrad<tol)) nfail++;
			dfree(grad); dfree(gradi); dcellfree(gpui);
		}
		dfree(grad_gpu);
	}
	/*matched filter of images with a residual background (bkgrnd-bkgrndc), removed on GPU with cfg.bkgrnd: the
	  gradients of the images without it (CPU), per subaperture and global normalization*/
	{
		shwfs_det_t detb=*det;//shallow copy with background levels
		detb.bkgrnd=5; detb.bkgrndc=2;
		gpu_shwfs_t *cub=gpu_shwfs_new(&lenslet, &detb, NULL, amp, 0, 0);
		dmat *intsb=ddup(ints_gpu);
		dadds(intsb, detb.bkgrnd-detb.bkgrndc);
		for(int sm=1; sm<=2; sm++){
			shwfs_grad_cfg_t gcfg={.type=PTYPE_MF, .saa=saa, .det=det, .model=&model, .sigmatch=sm, .siglev=siglev};
			shwfs_grad_cfg_t gcfgb=gcfg;
			gcfgb.det=&detb;
			gcfgb.bkgrnd=1;
			dmat *grad_gpu=NULL;
			gpu_shwfs_grad(&grad_gpu, cub, intsb, &gcfgb);
			for(int iframe=0; iframe<2; iframe++){
				dcell *gpui=ints_frame(ints_gpu, iframe, nsa, 8, 8);
				dmat *grad=NULL;
				shwfs_grad(&grad, gpui, &gcfg);
				dmat *gradi=drefcols(grad_gpu, iframe, 1);
				const real egrad=reldiff(grad, gradi);
				info("shwfs mtche with background sigmatch=%d frame %d: grad error %.2e\n", sm, iframe, egrad);
				if(!(egrad<tol)) nfail++;
				dfree(grad); dfree(gradi); dcellfree(gpui);
			}
			dfree(grad_gpu);
		}
		dfree(intsb);
		gpu_shwfs_free(cub);
	}
	/*noise: the mean of 100 noisy frames of a flat wavefront equals the noise free image within 5 sigma,
	  and the same seed gives the same noise*/
	{
		const int nf=100;
		const real bk=10, rne=2;
		shwfs_det_cfg_t detcfg2={.pts=pts, .wvl=wvl, .pixpsax=8, .pixpsay=8,
			.pixthetax=pixtheta, .pixthetay=pixtheta, .pixblur=0.3, .rne=rne, .bkgrnd=bk, .bkgrndc=bk};
		shwfs_det_t *det2=shwfs_det_new(&detcfg2);
		gpu_shwfs_t *cu2=gpu_shwfs_new(&lenslet, det2, NULL, amp, 0, 0);
		dmat *opd2=dnew(nopd, nf);
		dmat *i1=NULL, *i2=NULL;
		gpu_shwfs_noise(cu2, 5);
		gpu_shwfs_ints(&i1, cu2, opd2, NULL, 0, siglev, wvlwts);
		gpu_shwfs_noise(cu2, 5);
		dmat *opd3=drefcols(opd2, 0, 2);
		gpu_shwfs_ints(&i2, cu2, opd3, NULL, 0, siglev, wvlwts);
		int same=1;
		for(int k=0; k<2; k++){
			for(long i=0; i<NX(i1); i++) if(P(i1, i, k)!=P(i2, i, k)) same=0;
		}
		long nbad=0, npix=0;
		for(long isa=0; isa<nsa; isa++){
			const dmat *ref=P(ints_cpu[2], isa);
			for(long ip=0; ip<PN(ref); ip++){
				real m=0;
				for(int f=0; f<nf; f++) m+=P(i1, isa*PN(ref)+ip, f);
				m/=nf;
				const real sig=sqrt((MAX(P(ref, ip), 0)+bk+rne*rne)/nf);
				if(fabs(m-P(ref, ip))>5*sig) nbad++;
				npix++;
			}
		}
		info("shwfs noise: %ld of %ld pixels with mean outside 5 sigma; same seed reproduces: %d\n", nbad, npix, same);
		if(nbad>npix/1000||!same) nfail++;
		dfree(opd3); dfree(opd2); dfree(i1); dfree(i2); gpu_shwfs_free(cu2); shwfs_det_free(det2);
	}
	cellfree(model.mtche); dfree(model.i0sum); dfree(model.i0sumsum);
	dcellfree(gx); dcellfree(gy); dfree(saa);
	for(int iframe=0; iframe<5; iframe++) dcellfree(ints_cpu[iframe]);
	shwfs_ints_work_free(work);
	dfree(ints_gpu); dfree(opd);
	gpu_shwfs_free(cushwfs);
	shwfs_det_free(det); ptsfree(lenslet.pts); locfree(saloc); dfree(amp); dfree(wvl); dfree(wvlwts);
	return nfail;
}
/**
   Shack-Hartmann WFS with an OTF too large for the shared memory of the GPU
   image kernel (done in chunks): images of one frame.
*/
static int test_shwfs_large(void){
	const real tol=1e-4;
	const real dsa=0.5, pixtheta=0.5/206265.;
	loc_t *saloc=shwfs_saloc(2, dsa, 0, 0, 0);
	shwfs_lenslet_t lenslet={.pts=shwfs_pts(saloc, dsa, dsa/16), .areascale=1};
	const pts_t *pts=lenslet.pts;
	const long nsa=pts->nsa, nopd=nsa*pts->nxsa*pts->nxsa;
	dmat *amp=dnew(nopd, 1); dset(amp, 1);
	dmat *wvl=dnew(1, 1); P(wvl, 0)=0.7e-6;
	dmat *wvlwts=dnew(1, 1); P(wvlwts, 0)=1;
	shwfs_det_cfg_t detcfg={.pts=pts, .wvl=wvl, .pixpsax=16, .pixpsay=16, .pixthetax=pixtheta, .pixthetay=pixtheta,
		.notf=768, .pixblur=0.3};
	shwfs_det_t *det=shwfs_det_new(&detcfg);
	gpu_shwfs_t *cushwfs=gpu_shwfs_new(&lenslet, det, NULL, amp, 0, 0);
	if(!cushwfs){
		shwfs_det_free(det); ptsfree(lenslet.pts); locfree(saloc); dfree(amp); dfree(wvl); dfree(wvlwts);
		return 77;
	}
	const real siglev=1000;
	dmat *opd=dnew(nopd, 1);
	for(long isa=0; isa<nsa; isa++){
		for(long iy=0; iy<pts->nxsa; iy++){
			for(long ix=0; ix<pts->nxsa; ix++){
				const long i=(isa*pts->nxsa+iy)*pts->nxsa+ix;
				const real x=pts->origx[isa]+ix*pts->dx, y=pts->origy[isa]+iy*pts->dx;
				P(opd, i, 0)=50e-9*(x*x-y*y)+0.3*pixtheta*x-0.2*pixtheta*y;
			}
		}
	}
	dmat *ints_gpu=NULL;
	gpu_shwfs_ints(&ints_gpu, cushwfs, opd, NULL, 0, siglev, wvlwts);
	shwfs_ints_cfg_t cfg={.lenslet=&lenslet, .amp=amp, .det=det, .siglev=siglev, .wvlwts=wvlwts};
	shwfs_ints_work_t *work=shwfs_ints_work_new();
	dcell *ints_cpu=shwfs_ints_cpu(&cfg, opd, 0, work);
	dcell *gpui=ints_frame(ints_gpu, 0, nsa, 16, 16);
	const real eints=reldiffcell(ints_cpu, gpui);
	info("shwfs %dx%d OTF: ints error %.2e\n", det->notfx, det->notfy, eints);
	const int nfail=!(eints<tol);
	dcellfree(gpui); dcellfree(ints_cpu);
	shwfs_ints_work_free(work);
	dfree(ints_gpu); dfree(opd);
	gpu_shwfs_free(cushwfs);
	shwfs_det_free(det); ptsfree(lenslet.pts); locfree(saloc); dfree(amp); dfree(wvl); dfree(wvlwts);
	return nfail;
}
/** The pyramid WFS in GPU agrees with the CPU. */
static void gpu_pywfs_test(void **state){
	(void)state;
	if(!gpu_count()) skip();
	assert_int_equal(test_pywfs(), 0);
}
/** The Shack-Hartmann WFS in GPU agrees with the CPU. */
static void gpu_shwfs_test(void **state){
	(void)state;
	if(!gpu_count()) skip();
	assert_int_equal(test_shwfs(), 0);
}
/** The Shack-Hartmann WFS in GPU agrees with the CPU with a large OTF. */
static void gpu_shwfs_large_test(void **state){
	(void)state;
	if(!gpu_count()) skip();
	assert_int_equal(test_shwfs_large(), 0);
}
UNITTEST_MAIN(
	cmocka_unit_test(gpu_pywfs_test),
	cmocka_unit_test(gpu_shwfs_test),
	cmocka_unit_test(gpu_shwfs_large_test),
)
