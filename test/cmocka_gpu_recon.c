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
   \file cmocka_gpu_recon.c

   Test the GPU reconstruction of aos/recon_gpu.h (cuda/aos): the ray tracing
   between grids, whose transpose must be the adjoint, and, compared with the
   CPU versions, tomography, the Fourier domain preconditioner, DM fitting,
   MOAO fitting, and the solvers of assembled matrices; and the phase
   retrieval of aos/phase_gpu.h (of one subaperture and joint), which petal mode reconstruction uses. Built
   with CUDA; the tests are skipped if no GPU is available.
*/
#include "../aos/aos.h"
#include "unittest.h"
/*Geometry: 8x8 subapertures of 0.5 m, the pupil grid at 0.25 m with a guard band, and two
  layers of 32x32 points at 0.25 m.*/
#define NSA 8
#define DSA 0.5
#define DXP 0.25
#define NP 22
#define NPS 2
#define NXL 32
#define NWFS 3
static const real hts[NPS]={0, 6000};
/**
   Maximum absolute difference of a and b relative to the maximum absolute
   value of a, over all blocks. A missing block is taken as zero.
*/
static real reldiffcell(const dcell *a, const dcell *b){
	if(!a||!b||PN(a)!=PN(b)) return INFINITY;
	real dmax=0, amax=0;
	for(long ic=0; ic<PN(a); ic++){
		const dmat *ai=P(a, ic), *bi=P(b, ic);
		if(!ai&&!bi) continue;
		if(!ai||!bi){//compare the other with zero
			const dmat *ci=ai?ai:bi;
			for(long i=0; i<PN(ci); i++){
				dmax=MAX(dmax, fabs(P(ci, i)));
				if(ai) amax=MAX(amax, fabs(P(ai, i)));
			}
			continue;
		}
		if(PN(ai)!=PN(bi)) return INFINITY;
		for(long i=0; i<PN(ai); i++){
			dmax=MAX(dmax, fabs(P(ai, i)-P(bi, i)));
			amax=MAX(amax, fabs(P(ai, i)));
		}
	}
	return amax>0?dmax/amax:dmax;
}
/**
   Print the difference and count a failure if it exceeds tol.
*/
static int compare(const char *name, const dcell *cpu, const dcell *gpu, real tol){
	real err=reldiffcell(cpu, gpu);
	info("%-24s error %.2e (tolerance %.0e)\n", name, err, tol);
	return err<tol?0:1;
}
/**
   A cell of nb vectors of n[i] random numbers.
*/
static dcell *randcell(long nb, const long *n, rand_t *rstat){
	dcell *out=dcellnew(nb, 1);
	for(long i=0; i<nb; i++){
		if(n[i]){
			P(out, i)=dnew(n[i], 1);
			drandn(P(out, i), 1, rstat);
		}
	}
	return out;
}
/**
   The OPD of the DM commands a in each direction, HA*a, by which the
   solutions of DM fitting are compared.
*/
static dcell *ha_opd(const cell *HA, const dcell *a){
	dcell *opd=dcellnew(NX(HA), 1);
	for(long ifit=0; ifit<NX(HA); ifit++){
		for(long idm=0; idm<NY(HA); idm++){
			dspmm(&P(opd, ifit), (const dsp *)P(HA, ifit, idm), P(a, idm), "nn", 1);
		}
	}
	return opd;
}
/**
   The layers on square grids, as loc (with the height) and map.
*/
static void mklayers(loccell **xloc, mapcell **xmap){
	*xloc=loccellnew(NPS, 1);
	*xmap=mapcellnew(NPS, 1);
	for(int ips=0; ips<NPS; ips++){
		P(*xloc, ips)=mksqloc_auto(NXL, NXL, DXP, DXP);
		P(*xloc, ips)->ht=hts[ips];
		P(*xmap, ips)=mapnew(NXL, NXL, DXP, DXP);
		P(*xmap, ips)->ht=hts[ips];
	}
}
/**
   Inverse NEA of a WFS with the x, y, and cross terms.
*/
static dsp *mkneai(rand_t *rstat){
	const long nsa=NSA*NSA;
	dsp *nea=dspnew(2*nsa, 2*nsa, 4*nsa);
	long count=0;
	for(long ic=0; ic<2*nsa; ic++){
		nea->pp[ic]=count;
		const long isa=ic%nsa;
		const real cross=0.2*(randu(rstat)-0.5);
		if(ic>=nsa){
			nea->pi[count]=isa;
			nea->px[count]=cross;
			count++;
		}
		nea->pi[count]=ic;
		nea->px[count]=1+randu(rstat);
		count++;
		if(ic<nsa){
			nea->pi[count]=ic+nsa;
			nea->px[count]=cross;
			count++;
		}
	}
	nea->pp[2*nsa]=count;
	dsp *neat=dsptrans(nea);//make the cross terms symmetric
	dspadd(&nea, 0.5, neat, 0.5);
	dspfree(neat);
	return nea;
}
/**
   The inputs of tomography: two LGS WFS with tip/tilt removed (one rotated,
   one shifted) and an NGS WFS, predictive with wind.
*/
typedef struct{
	loc_t *ploc;
	loc_t *saloc;
	loccell *salocs;
	loccell *xloc;
	mapcell *xmap;
	dspcell *GP, *neai, *L2, *ZZT;
	dcell *TTF, *PTTF;
	dmat *hs, *thetax, *thetay, *misregx, *misregy, *misregc, *delay, *vx, *vy;
	tomo_op_t op;
	fdpcg_t *fdpcg;
}tomo_test_t;
static void tomo_test_init(tomo_test_t *t, rand_t *rstat){
	memset(t, 0, sizeof(*t));
	t->ploc=mksqloc_auto(NP, NP, DXP, DXP);
	loc_create_map(t->ploc);
	loc_create_stat(t->ploc);
	t->saloc=mksqloc(NSA, NSA, DSA, DSA, -NSA/2*DSA, -NSA/2*DSA);
	t->salocs=loccellnew(NWFS, 1);
	mklayers(&t->xloc, &t->xmap);
	dsp *GP=mkg(t->ploc, t->ploc, NULL, t->saloc, NULL, 0, 1, 0, 0, 1);
	t->GP=dspcellnew(NWFS, 1);
	t->neai=dspcellnew(NWFS, NWFS);
	t->TTF=dcellnew(NWFS, NWFS);
	const real hs[NWFS]={90e3, 90e3, INFINITY};
	const real thetax[NWFS]={5e-5, -5e-5, 0};
	const real thetay[NWFS]={0, 5e-5, -5e-5};
	t->hs=dnew(NWFS, 1); t->thetax=dnew(NWFS, 1); t->thetay=dnew(NWFS, 1);
	t->misregx=dnew(NWFS, 1); t->misregy=dnew(NWFS, 1); t->misregc=dnew(NWFS, 1); t->delay=dnew(NWFS, 1);
	const long nsa=t->saloc->nloc;
	for(int iwfs=0; iwfs<NWFS; iwfs++){
		P(t->salocs, iwfs)=locref(t->saloc);
		P(t->GP, iwfs)=dspref(GP);
		P(t->neai, iwfs, iwfs)=mkneai(rstat);
		P(t->hs, iwfs)=hs[iwfs];
		P(t->thetax, iwfs)=thetax[iwfs];
		P(t->thetay, iwfs)=thetay[iwfs];
		P(t->delay, iwfs)=0.002;
		if(isfinite(hs[iwfs])){//tip/tilt removed
			dmat *ttf=P(t->TTF, iwfs, iwfs)=dnew(2*nsa, 2);
			for(long isa=0; isa<nsa; isa++){
				P(ttf, isa, 0)=1;
				P(ttf, isa+nsa, 1)=1;
			}
		}
	}
	dspfree(GP);
	P(t->misregc, 0)=0.02;
	P(t->misregx, 1)=0.03;
	P(t->misregy, 1)=-0.02;
	t->PTTF=dcellpinv(t->TTF, t->neai);
	t->vx=dnew(NPS, 1); t->vy=dnew(NPS, 1);
	P(t->vx, 0)=10; P(t->vx, 1)=-5;
	P(t->vy, 0)=0; P(t->vy, 1)=8;
	const real r0=0.2, wt[NPS]={0.7, 0.3};
	t->L2=dspcellnew(NPS, NPS);
	t->ZZT=dspcellnew(NPS, NPS);
	for(int ips=0; ips<NPS; ips++){
		P(t->L2, ips, ips)=laplacian_map(NXL, NXL, DXP, r0, wt[ips]);
		dspscale(P(t->L2, ips, ips), 1e-6);//as maos (TOMOSCALE) so that the WFS terms are not negligible
		const long nloc=P(t->xloc, ips)->nloc;
		dsp *ZZT=P(t->ZZT, ips, ips)=dspnew(nloc, nloc, 1);
		const long icenter=loc_center(P(t->xloc, ips));
		for(long ic=0, count=0; ic<=nloc; ic++){
			ZZT->pp[ic]=count;
			if(ic==icenter){
				ZZT->pi[0]=icenter;
				ZZT->px[0]=pow(laplacian_coef(r0, wt[ips], DXP)*1e-6, 2)*1e-6;
				count++;
			}
		}
	}
	t->op=(tomo_op_t){.ploc=t->ploc, .xmap=t->xmap, .GP=t->GP, .neai=t->neai, .TTF=t->TTF, .PTTF=t->PTTF,
		.TTF_LHS=t->TTF, .PTTF_LHS=t->PTTF, .L2=t->L2, .ZZT=t->ZZT, .hs=t->hs, .thetax=t->thetax, .thetay=t->thetay,
		.misregx=t->misregx, .misregy=t->misregy, .misregc=t->misregc, .delay=t->delay, .vx=t->vx, .vy=t->vy};
	/*FDPCG of the high order WFS (the two LGS), as made by maos with the biharmonic regularization.*/
	long nx[NPS], ny[NPS];
	real os[NPS];
	cmat *invpsd=cnew(NPS*NXL*NXL, 1);
	for(int ips=0; ips<NPS; ips++){
		nx[ips]=ny[ips]=NXL;
		os[ips]=DSA/DXP;
		dsp *LL=dspmulsp(P(t->L2, ips, ips), P(t->L2, ips, ips), "tn");
		cmat *psd=cnew(NXL, NXL);
		for(spint ir=LL->pp[0]; ir<LL->pp[1]; ir++){
			P(psd, LL->pi[ir])=LL->px[ir];
		}
		cfft2(psd, -1);
		cfftshift(psd);
		const real eps=cmax(psd)*sqrt(2.220446049250313e-16);
		for(long i=0; i<NXL*NXL; i++){
			P(invpsd, ips*NXL*NXL+i)=creal(P(psd, i))+eps;
		}
		cfree(psd);
		dspfree(LL);
	}
	const long nwfs=2;
	dmat *dispx=dnew(NPS, nwfs), *dispy=dnew(NPS, nwfs);
	real neam[2];
	long iwfss[2];
	for(int iwfs=0; iwfs<nwfs; iwfs++){
		iwfss[iwfs]=iwfs;
		neam[iwfs]=dsptrace(P(t->neai, iwfs, iwfs), -1)/(2*nsa);
		for(int ips=0; ips<NPS; ips++){
			P(dispx, ips, iwfs)=hts[ips]*thetax[iwfs]+P(t->vx, ips)*P(t->delay, iwfs);
			P(dispy, ips, iwfs)=hts[ips]*thetay[iwfs]+P(t->vy, ips)*P(t->delay, iwfs);
		}
	}
	dmat *saa=dnew(nsa, 1);
	dset(saa, 1);
	csp *Mhat=fdpcg_mhat(NPS, nx, ny, NXL, NXL, DXP, t->saloc, P(saa), invpsd, nwfs, dispx, dispy, neam, iwfss, 0);
	t->fdpcg=fdpcg_new(Mhat, NPS, nx, ny, os, 1, t->xloc, 1, 0);
	cspfree(Mhat);
	dfree(saa); cfree(invpsd); dfree(dispx); dfree(dispy);
}
static void tomo_test_free(tomo_test_t *t){
	fdpcg_free(t->fdpcg);
	tomo_work_free(t->op.work);
	cellfree(t->GP); cellfree(t->neai); cellfree(t->L2); cellfree(t->ZZT);
	cellfree(t->TTF); cellfree(t->PTTF);
	dfree(t->hs); dfree(t->thetax); dfree(t->thetay); dfree(t->misregx); dfree(t->misregy);
	dfree(t->misregc); dfree(t->delay); dfree(t->vx); dfree(t->vy);
	cellfree(t->xloc); cellfree(t->xmap); cellfree(t->salocs);
	locfree(t->saloc); locfree(t->ploc);
}
/**
   The preconditioner as prefun_t for pcg().
*/
static void fdpcg_pre(dcell **xout, const void *A, const dcell *xin){
	fdpcg_apply(xout, (const fdpcg_t *)A, xin, 1);
}
/**
   Tomography: R, R', L, CG without and with FDPCG, and FDPCG alone.
*/
static int test_tomo(void){
	rand_t rstat;
	seed_rand(&rstat, 1);
	tomo_test_t t;
	tomo_test_init(&t, &rstat);
	const int maxit=20;
	gpu_tomo_t *gtomo=gpu_tomo_new(&t.op, t.salocs, NULL, maxit, 0, 0);
	if(!gtomo){
		tomo_test_free(&t);
		return 77;
	}
	int nfail=0;
	long ng[NWFS], nxs[NPS];
	for(int iwfs=0; iwfs<NWFS; iwfs++) ng[iwfs]=2*t.saloc->nloc;
	for(int ips=0; ips<NPS; ips++) nxs[ips]=NXL*NXL;
	dcell *g=randcell(NWFS, ng, &rstat);
	dcell *x=randcell(NPS, nxs, &rstat);
	dcell *c=NULL, *d=NULL;
	tomo_R(&c, &t.op, g, 2);
	gpu_tomo_R(&d, gtomo, g, 2);
	nfail+=compare("tomo R", c, d, 1e-4);
	cellfree(c); cellfree(d);
	tomo_Rt(&c, &t.op, x, 1);
	gpu_tomo_Rt(&d, gtomo, x, 1);
	nfail+=compare("tomo Rt", c, d, 1e-4);
	cellfree(c); cellfree(d);
	tomo_L(&c, &t.op, x, 1);
	gpu_tomo_L(&d, gtomo, x, 1);
	nfail+=compare("tomo L", c, d, 1e-4);
	cellfree(d);
	dcell *rhs=NULL;
	tomo_R(&rhs, &t.op, g, 1);
	pcg(&c, tomo_L, &t.op, NULL, NULL, rhs, 0, maxit);
	gpu_tomo_solve(&d, gtomo, rhs);
	nfail+=compare("tomo CG", c, d, 1e-3);
	gpu_tomo_free(gtomo);
	/*the modes removed only in L*/
	tomo_op_t op2=t.op;
	op2.TTF=NULL;
	op2.PTTF=NULL;
	gtomo=gpu_tomo_new(&op2, t.salocs, NULL, maxit, 0, 0);
	cellfree(c); cellfree(d);
	tomo_R(&c, &op2, g, 1);
	gpu_tomo_R(&d, gtomo, g, 1);
	nfail+=compare("tomo R without TTF", c, d, 1e-4);
	cellfree(c); cellfree(d);
	tomo_L(&c, &op2, x, 1);
	gpu_tomo_L(&d, gtomo, x, 1);
	nfail+=compare("tomo L with TTF_LHS only", c, d, 1e-4);
	gpu_tomo_free(gtomo);
	/*a WFS not used (skip)*/
	tomo_op_t op3=t.op;
	lmat *skip=lnew(NWFS, 1);
	P(skip, 1)=1;
	op3.skip=skip;
	gtomo=gpu_tomo_new(&op3, t.salocs, NULL, maxit, 0, 0);
	cellfree(c); cellfree(d);
	tomo_R(&c, &op3, g, 1);
	gpu_tomo_R(&d, gtomo, g, 1);
	nfail+=compare("tomo R with skip", c, d, 1e-4);
	cellfree(c); cellfree(d);
	tomo_Rt(&c, &op3, x, 1);
	gpu_tomo_Rt(&d, gtomo, x, 1);
	nfail+=compare("tomo Rt with skip", c, d, 1e-4);
	cellfree(c); cellfree(d);
	tomo_L(&c, &op3, x, 1);
	gpu_tomo_L(&d, gtomo, x, 1);
	nfail+=compare("tomo L with skip", c, d, 1e-4);
	gpu_tomo_free(gtomo);
	lfree(skip);
	/*with the preconditioner*/
	gtomo=gpu_tomo_new(&t.op, t.salocs, t.fdpcg, maxit, 0, 0);
	dcellzero(c);
	pcg(&c, tomo_L, &t.op, fdpcg_pre, t.fdpcg, rhs, 0, maxit);
	cellfree(d);
	gpu_tomo_solve(&d, gtomo, rhs);
	nfail+=compare("tomo CG with FDPCG", c, d, 5e-3);//CG in GPU stops when r'z is below FLT_EPSILON of the start
	gpu_tomo_free(gtomo);
	gpu_fdpcg_t *gfdpcg=gpu_fdpcg_new(t.fdpcg, 0);
	cellfree(c); cellfree(d);
	fdpcg_apply(&c, t.fdpcg, x, 1);
	gpu_fdpcg_apply(&d, gfdpcg, x);
	nfail+=compare("fdpcg", c, d, 1e-4);
	gpu_fdpcg_free(gfdpcg);
	cellfree(c); cellfree(d); cellfree(g); cellfree(x); cellfree(rhs);
	tomo_test_free(&t);
	return nfail;
}
/**
   The turbulence for the DM fitting from it (ideal tomography) in CPU.
*/
typedef struct{
	dcell *screen;
	dmat *ht, *vx, *vy;
	atm_screen_cfg_t cfg;
	real dt;
	long isim;
}atm_test_t;
/**
   dmfit_t.opd_fun: the OPD of the turbulence on floc in each fitting direction, by atm_opd().
*/
static void atm_test_opd(dcell *opd, const dmfit_t *fit){
	const atm_test_t *at=(const atm_test_t *)fit->opd_data;
	for(long ifit=0; ifit<PN(opd); ifit++){
		dmat *o=NULL;
		atm_opd(&o, &at->cfg, fit->cfg.floc, P(fit->cfg.hs, ifit), P(fit->cfg.thetax, ifit), P(fit->cfg.thetay, ifit),
			at->dt, at->isim, 1);
		dadd(&P(opd, ifit), 1, o, 1);
		dfree(o);
	}
}
/**
   DM fitting with two DMs in three directions, with slaving, the piston
   constraint, and Tikhonov regularization: right and left hand sides and CG.
   With the cache grids, in one direction on axis so that the second
   interpolation of the cache is exact. Without layers, from the turbulence
   (ideal tomography). MOAO fitting of the residual of the layers after the DMs
   in two directions.
*/
static int test_fit(void){
	rand_t rstat;
	seed_rand(&rstat, 2);
	loccell *xloc;
	mapcell *xmap;
	mklayers(&xloc, &xmap);
	loc_t *floc=mksqloc_auto(24, 24, DXP, DXP);
	dsp *W0=NULL;
	dmat *W1=NULL;
	mkw_circular(floc, 0, 0, 2.5, &W0, &W1);
	loccell *aloc=loccellnew(2, 1);
	P(aloc, 0)=mksqloc_auto(13, 13, DSA, DSA);
	P(aloc, 1)=mksqloc_auto(15, 15, DSA, DSA);
	P(aloc, 1)->ht=hts[1];
	dmat *thetax=dnew(3, 1), *thetay=dnew(3, 1), *wt=dnew(3, 1), *hs=dnew(3, 1);
	P(thetax, 1)=5e-5; P(thetay, 2)=-5e-5;
	P(wt, 0)=2; P(wt, 1)=1; P(wt, 2)=1;
	dset(hs, INFINITY);
	const int maxit=20;//the problems are ill conditioned: CG in single and double precision drift apart with more iterations
	dmfit_cfg_t cfg={.xloc=xloc, .floc=floc, .aloc=aloc, .W0=W0, .W1=W1, .thetax=thetax, .thetay=thetay,
		.wt=wt, .hs=hs, .alg=1, .maxit=maxit, .tikcr=1e-6, .lrt_piston=1, .slave=1, .actthres=0.3};
	dmfit_t *fit=dmfit_new(&cfg);
	gpu_dmfit_t *gfit=gpu_dmfit_new(fit, NULL, NULL, maxit, 0, 0);
	int nfail=0;
	long nxs[NPS], nas[2];
	for(int ips=0; ips<NPS; ips++) nxs[ips]=NXL*NXL;
	for(int idm=0; idm<2; idm++) nas[idm]=P(aloc, idm)->nloc;
	dcell *x=randcell(NPS, nxs, &rstat);
	dcell *a=randcell(2, nas, &rstat);
	dcell *c=NULL, *d=NULL;
	dmfit_rhs(&c, fit, x, 1);
	gpu_dmfit_rhs(&d, gfit, x, 1);
	nfail+=compare("dmfit rhs", c, d, 1e-4);
	cellfree(c); cellfree(d);
	dmfit_lhs(&c, fit, a, 1);
	gpu_dmfit_lhs(&d, gfit, a, 1);
	nfail+=compare("dmfit lhs", c, d, 1e-4);
	cellfree(c); cellfree(d);
	dmfit_solve(&c, fit, x);
	gpu_dmfit_solve(&d, gfit, x);
	{
		dcell *oc=ha_opd(fit->HA, c), *od=ha_opd(fit->HA, d);
		nfail+=compare("dmfit CG (OPD)", oc, od, 1e-3);
		cellfree(oc); cellfree(od);
	}
	/*grids that do not cover floc: the layers are smaller than it, the first DM ends on its edge, and the second
	  before it. The points within one grid step beyond an edge get the edge value (bilinear), or the stencil is cut
	  and renormalized (cubic, also with the negative weights of iac<0.25), as in CPU.*/
	for(int icubic=0; icubic<3; icubic++){
		loccell *xloc2=loccellnew(NPS, 1);
		long nxs2[NPS], nas2[2];
		for(int ips=0; ips<NPS; ips++){
			P(xloc2, ips)=mksqloc_auto(19, 19, DXP, DXP);
			P(xloc2, ips)->ht=hts[ips];
			nxs2[ips]=P(xloc2, ips)->nloc;
		}
		loccell *aloc2=loccellnew(2, 1);
		P(aloc2, 0)=mksqloc(12, 12, DSA, DSA, -3, -3);//[-3, 2.5]: the edge of floc on the low side
		P(aloc2, 1)=mksqloc_auto(11, 11, DSA, DSA);
		P(aloc2, 1)->ht=hts[1];
		for(int idm=0; idm<2; idm++){
			P(aloc2, idm)->iac=icubic==0?0:(icubic==1?0.3:0.223);
			nas2[idm]=P(aloc2, idm)->nloc;
		}
		dmfit_cfg_t cfg2=cfg;
		cfg2.xloc=xloc2;
		cfg2.aloc=aloc2;
		dmfit_t *fit2=dmfit_new(&cfg2);
		gpu_dmfit_t *gfit2=gpu_dmfit_new(fit2, NULL, NULL, maxit, 0, 0);
		dcell *x2=randcell(NPS, nxs2, &rstat);
		dcell *a2=randcell(2, nas2, &rstat);
		dcell *c2=NULL, *d2=NULL;
		const char *name=icubic==0?"linear":(icubic==1?"cubic 0.3":"cubic 0.223");
		char str[64];
		dmfit_rhs(&c2, fit2, x2, 1);
		gpu_dmfit_rhs(&d2, gfit2, x2, 1);
		snprintf(str, sizeof(str), "dmfit rhs edge %s", name);
		nfail+=compare(str, c2, d2, 1e-4);
		cellfree(c2); cellfree(d2);
		dmfit_lhs(&c2, fit2, a2, 1);
		gpu_dmfit_lhs(&d2, gfit2, a2, 1);
		snprintf(str, sizeof(str), "dmfit lhs edge %s", name);
		nfail+=compare(str, c2, d2, 1e-4);
		cellfree(c2); cellfree(d2);
		cellfree(x2); cellfree(a2);
		gpu_dmfit_free(gfit2);
		dmfit_free(fit2);
		cellfree(xloc2); cellfree(aloc2);
	}
	/*stuck, floating, and extrapolated actuators, applied in GPU by actT*/
	{
		lcell *stuck=lcellnew(2, 1), *flt=lcellnew(2, 1);
		P(stuck, 0)=lnew(nas[0], 1);
		P(P(stuck, 0), nas[0]/2)=1;
		P(P(stuck, 0), nas[0]/2+3)=1;
		P(flt, 1)=lnew(nas[1], 1);
		P(P(flt, 1), nas[1]/2+1)=1;
		dmfit_cfg_t cfg2=cfg;
		cfg2.actstuck=stuck;
		cfg2.actfloat=flt;
		cfg2.exclude_stuck=1;
		cfg2.extrap=1;
		dmfit_t *fit2=dmfit_new(&cfg2);
		if(!fit2->actT) nfail++;
		gpu_dmfit_t *gfit2=gpu_dmfit_new(fit2, NULL, NULL, maxit, 0, 0);
		dcell *c2=NULL, *d2=NULL;
		dmfit_rhs(&c2, fit2, x, 1);
		gpu_dmfit_rhs(&d2, gfit2, x, 1);
		nfail+=compare("dmfit rhs with actT", c2, d2, 1e-4);
		cellfree(c2); cellfree(d2);
		dmfit_lhs(&c2, fit2, a, 1);
		gpu_dmfit_lhs(&d2, gfit2, a, 1);
		nfail+=compare("dmfit lhs with actT", c2, d2, 1e-4);
		cellfree(c2); cellfree(d2);
		gpu_dmfit_free(gfit2);
		dmfit_free(fit2);
		cellfree(stuck); cellfree(flt);
	}
	/*the cache grids of the DMs and layers at the sampling of floc, in the direction on axis*/
	{
		dmat *tx1=dnew(1, 1), *ty1=dnew(1, 1), *wt1=dnew(1, 1), *hs1=dnew(1, 1);
		P(wt1, 0)=1; P(hs1, 0)=INFINITY;
		dmfit_cfg_t cfg1=cfg;
		cfg1.thetax=tx1; cfg1.thetay=ty1; cfg1.wt=wt1; cfg1.hs=hs1;
		dmfit_t *fit1=dmfit_new(&cfg1);
		mapcell *acmap=mapcellnew(2, 1), *xcmap=mapcellnew(NPS, 1);
		for(int idm=0; idm<2; idm++){
			P(acmap, idm)=mapnew(24, 24, DXP, DXP);//the grid of floc
			P(acmap, idm)->ht=P(aloc, idm)->ht;
		}
		for(int ips=0; ips<NPS; ips++){
			P(xcmap, ips)=mapnew(24, 24, DXP, DXP);
			P(xcmap, ips)->ht=hts[ips];
		}
		gpu_dmfit_t *gfit1=gpu_dmfit_new(fit1, acmap, xcmap, maxit, 0, 0);
		dcell *c1=NULL, *d1=NULL;
		dmfit_rhs(&c1, fit1, x, 1);
		gpu_dmfit_rhs(&d1, gfit1, x, 1);
		nfail+=compare("dmfit rhs with cache", c1, d1, 1e-4);
		cellfree(c1); cellfree(d1);
		dmfit_lhs(&c1, fit1, a, 1);
		gpu_dmfit_lhs(&d1, gfit1, a, 1);
		nfail+=compare("dmfit lhs with cache", c1, d1, 1e-4);
		cellfree(c1); cellfree(d1);
		gpu_dmfit_free(gfit1);
		dmfit_free(fit1);
		cellfree(acmap); cellfree(xcmap);
		dfree(tx1); dfree(ty1); dfree(wt1); dfree(hs1);
	}
	/*ideal tomography: the OPD from the turbulence, by atm_opd() in CPU (opd_fun) and gpu_atm_t in GPU*/
	{
		atm_test_t at={0};
		at.screen=dcellnew(NPS, 1);
		for(int ips=0; ips<NPS; ips++){
			P(at.screen, ips)=dnew(64, 64);
			drandn(P(at.screen, ips), 1e-7, &rstat);
		}
		at.ht=dnew(NPS, 1); at.vx=dnew(NPS, 1); at.vy=dnew(NPS, 1);
		for(int ips=0; ips<NPS; ips++){
			P(at.ht, ips)=hts[ips];
		}
		P(at.vx, 0)=10; P(at.vy, 1)=-7;
		at.cfg=(atm_screen_cfg_t){.screen=at.screen, .ht=at.ht, .vx=at.vx, .vy=at.vy, .dx=DXP};
		at.dt=0.002; at.isim=3;
		dmfit_cfg_t cfg2=cfg;
		cfg2.xloc=NULL;
		dmfit_t *fit2=dmfit_alloc(&cfg2);
		fit2->opd_fun=atm_test_opd;
		fit2->opd_data=&at;
		dmfit_setup(fit2);
		gpu_atm_t *gatm=gpu_atm_new(&at.cfg, 0);
		gpu_dmfit_t *gfit2=gpu_dmfit_new(fit2, NULL, NULL, maxit, 0, 0);
		gpu_dmfit_set_atm(gfit2, gatm, at.dt, at.isim);
		dcell *c2=NULL, *d2=NULL;
		dmfit_rhs(&c2, fit2, NULL, 1);
		gpu_dmfit_rhs(&d2, gfit2, NULL, 1);
		nfail+=compare("dmfit rhs from atm", c2, d2, 1e-4);
		cellfree(c2); cellfree(d2);
		dmfit_solve(&c2, fit2, NULL);
		gpu_dmfit_solve(&d2, gfit2, NULL);
		dcell *oc=ha_opd(fit2->HA, c2), *od=ha_opd(fit2->HA, d2);
		nfail+=compare("dmfit CG from atm (OPD)", oc, od, 1e-3);
		cellfree(oc); cellfree(od); cellfree(c2); cellfree(d2);
		gpu_dmfit_free(gfit2);
		gpu_atm_free(gatm);
		dmfit_free(fit2);
		cellfree(at.screen); dfree(at.ht); dfree(at.vx); dfree(at.vy);
	}
	/*MOAO on the residual of the layers after the DMs (c)*/
	loccell *mloc=loccellnew(1, 1);
	P(mloc, 0)=mksqloc_auto(13, 13, DSA, DSA);
	moaofit_cfg_t mcfg={.aloc=mloc, .floc=floc, .W0=W0, .W1=W1, .D=5, .lrt_ptt=1, .slave=1, .maxit=maxit};
	moaofit_t *moao=moaofit_new(&mcfg);
	dmat *mthetax=dnew(2, 1), *mthetay=dnew(2, 1), *mhs=dnew(2, 1);
	P(mthetax, 0)=-5e-5; P(mthetay, 1)=5e-5;
	P(mhs, 0)=INFINITY; P(mhs, 1)=90e3;
	gpu_moaofit_t *gmoao=gpu_moaofit_new(moao, xloc, aloc, mthetax, mthetay, mhs, 0);
	dcell *ma=dcellnew(2, 1);
	for(int idir=0; idir<2; idir++){
		dmat *opd=dnew(floc->nloc, 1);
		for(int ips=0; ips<NPS; ips++){
			prop(ADDR((propdata_t){.locin=P(xloc, ips), .phiin=P(P(x, ips)), .locout=floc, .phiout=P(opd), .alpha=1,
				.hs=P(mhs, idir), .thetax=P(mthetax, idir), .thetay=P(mthetay, idir)}));
		}
		for(int idm=0; idm<2; idm++){
			prop(ADDR((propdata_t){.locin=P(aloc, idm), .phiin=P(P(c, idm)), .locout=floc, .phiout=P(opd), .alpha=-1,
				.hs=P(mhs, idir), .thetax=P(mthetax, idir), .thetay=P(mthetay, idir)}));
		}
		moaofit_solve(&P(ma, idir), moao, opd);
		dfree(opd);
	}
	dcell *mb=NULL;
	gpu_moaofit_solve(&mb, gmoao, x, c);
	{
		dcell *oa=dcellnew(2, 1), *ob=dcellnew(2, 1);
		for(int idir=0; idir<2; idir++){
			dspmm(&P(oa, idir), P(moao->HA, 0), P(ma, idir), "nn", 1);
			dspmm(&P(ob, idir), P(moao->HA, 0), P(mb, idir), "nn", 1);
		}
		nfail+=compare("moao CG (OPD)", oa, ob, 1e-3);
		cellfree(oa); cellfree(ob);
	}
	gpu_moaofit_free(gmoao);
	moaofit_free(moao);
	cellfree(ma); cellfree(mb); cellfree(mloc);
	dfree(mthetax); dfree(mthetay); dfree(mhs);
	gpu_dmfit_free(gfit);
	dmfit_free(fit);
	cellfree(c); cellfree(d); cellfree(x); cellfree(a);
	dfree(thetax); dfree(thetay); dfree(wt); dfree(hs);
	cellfree(aloc); dspfree(W0); dfree(W1); locfree(floc);
	cellfree(xloc); cellfree(xmap);
	return nfail;
}
/**
   Solvers of assembled matrices: CG with a sparse left hand side with low rank
   terms and a right hand side, Cholesky back substitution, and the inverse.
*/
static int test_muv(void){
	rand_t rstat;
	seed_rand(&rstat, 3);
	const long nb[2]={40, 30};
	const long n=nb[0]+nb[1];
	/*Banded SPD matrix in 2x2 sparse blocks, with a low rank term.*/
	dmat *A=dnew(n, n);
	for(long i=0; i<n; i++){
		P(A, i, i)=4+randu(&rstat);
		if(i+1<n) P(A, i, i+1)=P(A, i+1, i)=-1;
		if(i+7<n) P(A, i, i+7)=P(A, i+7, i)=-0.5;
	}
	muv_t L={0}, R={0};
	L.M=(cell *)dspcellnew(2, 2);
	R.M=(cell *)dspcellnew(2, 2);
	for(int iy=0; iy<2; iy++){
		for(int ix=0; ix<2; ix++){
			dmat *sub=dsub(A, ix?nb[0]:0, nb[ix], iy?nb[0]:0, nb[iy]);
			P((dspcell *)L.M, ix, iy)=d2sp(sub, 0);
			dfree(sub);
			sub=dnew(nb[ix], nb[iy]);
			drandn(sub, 1, &rstat);
			P((dspcell *)R.M, ix, iy)=d2sp(sub, 0);
			dfree(sub);
		}
	}
	dfree(A);
	L.U=randcell(2, nb, &rstat);
	L.V=dcelldup(L.U);
	dcellscale(L.V, -0.1);//M-U*V' stays SPD
	L.alg=1;
	L.maxit=200;
	int nfail=0;
	dcell *b=randcell(2, nb, &rstat);
	dcell *c=NULL, *d=NULL;
	muv_solve(&c, &L, &R, b);
	gpu_muv_t *gmuv=gpu_muv_new(&L, &R, L.maxit, 0);
	gpu_muv_solve(&d, gmuv, b);
	nfail+=compare("muv CG", c, d, 1e-3);//converged; CG in GPU stops when r'z is below FLT_EPSILON of the start
	gpu_muv_free(gmuv);
	cellfree(d);
	/*the direct solvers are compared with the CPU ones (the CG of CPU stops at
	  a larger residual in single precision)*/
	muv_direct_prep(&L, 0);
	L.alg=0;//muv_solve() selects the solver by alg
	cellfree(c);
	muv_solve(&c, &L, &R, b);
	gmuv=gpu_muv_new(&L, &R, 0, 0);
	gpu_muv_solve(&d, gmuv, b);
	nfail+=compare("muv Cholesky", c, d, 1e-4);
	gpu_muv_free(gmuv);
	cellfree(d);
	muv_direct_free(&L);
	muv_direct_prep(&L, 1e-14);
	L.alg=2;
	cellfree(c);
	muv_solve(&c, &L, &R, b);
	gmuv=gpu_muv_new(&L, &R, 0, 0);
	gpu_muv_solve(&d, gmuv, b);
	nfail+=compare("muv inverse", c, d, 1e-4);
	gpu_muv_free(gmuv);
	muv_free(&L); muv_free(&R);
	cellfree(b); cellfree(c); cellfree(d);
	return nfail;
}
/**
   Gerchberg-Saxton phase retrieval of petal modes: petal_solve() with the
   phase retrieval in GPU (petal_set_gpu()) agrees with the CPU, from no initial
   phase and from a zonal one, and gpu_gs_solve() without modes (the pupil
   amplitude fixed) with gerchberg_saxton().
*/
static int test_gs(void){
	int nfail=0;
	const long n=16, npetal=6, npsf=2*n;
	dmat *amp=dnew(n, n);
	for(long iy=0; iy<n; iy++){
		for(long ix=0; ix<n; ix++){
			P(amp, ix, iy)=(pow(ix-7.3, 2)+pow(iy-7.6, 2))<=56?1:0;
		}
	}
	dmat *m=dnew(npetal, 1);
	const real mv[3]={0.4, -0.25, 0.15};
	for(int i=0; i<3; i++){
		P(m, i)=mv[i];
		P(m, i+3)=-mv[i];
	}
	dmat *phi=petal_mkopd(n, n, n/2-0.5, n/2-0.5, npetal, 0, m);
	dcell *ints=dcellnew(1, 1);
	{//PSF with peak at (npsf/2, npsf/2)
		cmat *wvf=cnew(2*n, 2*n);
		cembed_wvf(wvf, P(phi), P(amp), n, n, TWOPI, 0);
		cfft2(wvf, -1);
		cfftshift(wvf);
		dmat *psf0=NULL;
		cabs2_to(&psf0, 0, wvf, 1);
		P(ints, 0)=dnew(npsf, npsf);
		dembed(P(ints, 0), psf0, 0);
		dfree(psf0);
		cfree(wvf);
	}
	petal_t *petal=petal_new(NULL, 1, amp, 0, 0, npetal, 0, npsf, 1);
	dmat *phib=dnew(n, n);//a zonal initial phase
	for(long i=0; i<PN(phib); i++) P(phib, i)=0.1*sin(0.3*i);
	dcell *phic=NULL, *phig=NULL;
	dmat *mc=NULL, *mg=NULL, *mc2=NULL, *mg2=NULL;
	petal_solve(&phic, &mc, petal, ints, NULL, 50);
	petal_solve(NULL, &mc2, petal, ints, phib, 20);
	const dmat *amp1, *mode, *rmod;
	real fembed;
	petal_gs_input(&amp1, &mode, &rmod, &fembed, petal, 0);
	petal_set_gpu(petal, 0, gpu_gs_new(amp1, mode, rmod, fembed, 0));
	petal_solve(&phig, &mg, petal, ints, NULL, 50);
	petal_solve(NULL, &mg2, petal, ints, phib, 20);
	dcell *a=dcellnew(3, 1), *b=dcellnew(3, 1);
	P(a, 0)=dref(mc); P(b, 0)=dref(mg);
	P(a, 1)=dref(P(phic, 0)); P(b, 1)=dref(P(phig, 0));
	P(a, 2)=dref(mc2); P(b, 2)=dref(mg2);
	nfail+=compare("petal phase retrieval", a, b, 1e-6);
	cellfree(a); cellfree(b);
	a=dcellnew(1, 1); b=dcellnew(1, 1);
	{//no modes: the pupil amplitude is fixed
		dmat *amp2=dnew(npsf, npsf);
		for(long i=0; i<PN(amp2); i++) P(amp2, i)=sqrt(MAX(P(P(ints, 0), i), 0)/dmax(P(ints, 0)));
		gerchberg_saxton(&P(a, 0), NULL, amp, amp2, NULL, NULL, NULL, 2, 20);
		gpu_gs_t *gs=gpu_gs_new(amp, NULL, NULL, 2, 0);
		nfail+=gpu_gs_solve(&P(b, 0), NULL, gs, amp2, NULL, 20)?1:0;
		gpu_gs_free(gs);
		dfree(amp2);
		for(long i=0; i<n*n; i++){//the phase is arbitrary where the amplitude is 0
			if(!P(amp, i)) P(P(a, 0), i)=P(P(b, 0), i)=0;
		}
	}
	nfail+=compare("phase retrieval", a, b, 1e-5);//no modal projection damps the round off of the FFTs
	cellfree(a); cellfree(b);
	cellfree(phic); cellfree(phig);
	dfree(mc); dfree(mg); dfree(mc2); dfree(mg2);
	dfree(phib);
	petal_free(petal);
	cellfree(ints);
	dfree(phi); dfree(m); dfree(amp);
	return nfail;
}
/**
   A centered grid of nx*nx points at the sampling dx and the height ht, filled with random numbers.
*/
static map_t *mkgrid_rand(long nx, real dx, real ht, real iac, rand_t *rstat){
	map_t *m=mapnew(nx, nx, dx, dx);
	m->ox=m->oy=-(nx/2)*dx;
	m->ht=ht;
	m->iac=iac;
	drandn((dmat*)m, 1, rstat);
	return m;
}
/**
   Ray tracing between grids in GPU (gpu_prop_grid_map()), from a grid at a
   height (like a DM or a layer) to a pupil grid along a direction, with linear
   and cubic interpolation: the transpose ray tracing (a gather or, for matched
   sampling, the reverse interpolation) must be the adjoint of the forward one,
   <y, H x> = <H' y, x>. The cases cover an input that covers the output, one
   that does not (points beyond its edge are clamped or the cubic stencil cut),
   and matched sampling with and without clamped points.

   @return Number of failures.
*/
static int test_prop(void){
	rand_t rstat;
	seed_rand(&rstat, 1);
	int nfail=0;
	const struct{
		long nin; real dxin; long nout; real dxout; const char *name;
	} cases[]={
		{30, 0.5, 100, 0.1, "covered"},
		{18, 0.5, 100, 0.1, "edge"},
		{95, 0.1, 100, 0.1, "matched edge"},
		{104, 0.1, 100, 0.1, "matched"},
	};
	const real iacs[]={0, 0.3, 0.223};//linear, cubic (0.223 has negative weights)
	for(unsigned int ic=0; ic<sizeof(cases)/sizeof(cases[0]); ic++){
		for(unsigned int ii=0; ii<sizeof(iacs)/sizeof(iacs[0]); ii++){
			map_t *x=mkgrid_rand(cases[ic].nin, cases[ic].dxin, 1000, iacs[ii], &rstat);
			map_t *y=mkgrid_rand(cases[ic].nout, cases[ic].dxout, 0, 0, &rstat);
			map_t *hx=map_new_like(y);//zero, the grid of y
			map_t *hty=map_new_like(x);
			const real thetax=0.13/1000, thetay=-0.07/1000;//displacement of 0.13 m at the height of the grid
			gpu_prop_grid_map(hx, x, thetax, thetay, INFINITY, 1, 0, 0);//hx=H*x
			gpu_prop_grid_map(y, hty, thetax, thetay, INFINITY, 1, 1, 0);//hty=H'*y
			const real a=ddot((dmat*)y, (dmat*)hx), b=ddot((dmat*)hty, (dmat*)x);
			const real err=fabs(a-b)/fabs(a);
			info("map2map %s iac=%g: <y,Hx>=%g <H'y,x>=%g, relative difference %.2e\n", cases[ic].name, iacs[ii], a, b, err);
			if(!(err<1e-5)||a==0) nfail++;
			mapfree(x); mapfree(y); mapfree(hx); mapfree(hty);
		}
	}
	return nfail;
}
/** Tomography and FDPCG in GPU agree with the CPU. */
static void gpu_tomo_test(void **state){
	(void)state;
	if(!gpu_count()) skip();
	assert_int_equal(test_tomo(), 0);
}
/** DM fitting and MOAO fitting in GPU agree with the CPU. */
static void gpu_fit_test(void **state){
	(void)state;
	if(!gpu_count()) skip();
	assert_int_equal(test_fit(), 0);
}
/** The solvers of assembled matrices in GPU agree with the CPU. */
static void gpu_muv_test(void **state){
	(void)state;
	if(!gpu_count()) skip();
	assert_int_equal(test_muv(), 0);
}
/**
   PSF (peak at (n, n)) of amp*exp(i*phi), embedded by 2.
*/
static dmat *gs_psf(const dmat *amp, const dmat *phi){
	const long n=NX(amp);
	cmat *wvf=cnew(2*n, 2*n);
	cembed_wvf(wvf, P(phi), P(amp), n, NY(amp), TWOPI, 0);
	cfft2(wvf, -1);
	cfftshift(wvf);
	dmat *psf=NULL;
	cabs2_to(&psf, 0, wvf, 1);
	cfree(wvf);
	return psf;
}
/**
   Joint phase retrieval of petal modes of a 2x2 WFS and a full aperture WFS:
   petal_joint_solve() with the phase retrieval in GPU (petal_joint_set_gpu())
   agrees with the CPU.
*/
static int test_gs_joint(void){
	const long n=16, n2=n/2, npetal=6;
	const real c=n/2-0.5;
	dmat *amp=dnew(n, n);
	for(long iy=0; iy<n; iy++){
		for(long ix=0; ix<n; ix++){
			P(amp, ix, iy)=(pow(ix-c, 2)+pow(iy-c, 2))<=64?1:0;
		}
	}
	dmat *m=dnew(npetal, 1);
	const real mv[6]={0.3, -0.2, 0.1, 0.25, -0.15, -0.3};
	for(int i=0; i<npetal; i++) P(m, i)=mv[i];
	dmat *phi=petal_mkopd(n, n, c, c, npetal, 0, m);
	for(long iy=0; iy<n; iy++){
		for(long ix=0; ix<n; ix++){
			P(phi, ix, iy)+=0.02*(ix-c)-0.015*(iy-c);
		}
	}
	dcell *ints=dcellnew(5, 1);
	dmat *ampq=dnew(n2*n2*4, 1);
	loc_t *saloc=locnew(4, 1, 1);
	for(int isa=0; isa<4; isa++){
		const long ox=(isa%2)*n2, oy=(isa/2)*n2;
		saloc->locx[isa]=ox-c;
		saloc->locy[isa]=oy-c;
		dmat *aq=dnew(n2, n2), *pq=dnew(n2, n2);
		for(long iy=0; iy<n2; iy++){
			for(long ix=0; ix<n2; ix++){
				P(aq, ix, iy)=P(amp, ix+ox, iy+oy);
				P(pq, ix, iy)=P(phi, ix+ox, iy+oy);
				P(ampq, ix+iy*n2+isa*n2*n2)=P(aq, ix, iy);
			}
		}
		P(ints, isa)=gs_psf(aq, pq);
		dfree(aq); dfree(pq);
	}
	P(ints, 4)=gs_psf(amp, phi);
	petal_t *pp[2];
	pp[0]=petal_new(saloc, 1, ampq, 0, 0, npetal, 0, n, 0);
	pp[1]=petal_new(NULL, 1, amp, 0, 0, npetal, 0, 2*n, 1);
	const real wvl[2]={1, 1.2};
	petal_joint_t *pj=petal_joint_new(pp, wvl, NULL, 2, 5);
	dcell *a=dcellnew(1, 1), *b=dcellnew(1, 1);
	petal_joint_solve(&P(a, 0), pj, ints, 50);
	const dcell *amp1;
	const dmat *mode, *rmod;
	real fembed;
	petal_joint_gs_input(&amp1, &mode, &rmod, &fembed, pj);
	petal_joint_set_gpu(pj, gpu_gs_joint_new(amp1, mode, rmod, fembed, 0));
	petal_joint_solve(&P(b, 0), pj, ints, 50);
	int nfail=compare("joint petal phase retrieval", a, b, 1e-6);
	cellfree(a); cellfree(b);
	petal_joint_free(pj);
	petal_free(pp[0]); petal_free(pp[1]);
	locfree(saloc);
	cellfree(ints);
	dfree(ampq); dfree(phi); dfree(m); dfree(amp);
	return nfail;
}
/** Phase retrieval in GPU agrees with the CPU. */
static void gpu_gs_test(void **state){
	(void)state;
	if(!gpu_count()) skip();
	assert_int_equal(test_gs(), 0);
	assert_int_equal(test_gs_joint(), 0);
}
/** The transpose ray tracing between grids in GPU is the adjoint of the forward one. */
static void gpu_prop_test(void **state){
	(void)state;
	if(!gpu_count()) skip();
	assert_int_equal(test_prop(), 0);
}
UNITTEST_MAIN(
	cmocka_unit_test(gpu_prop_test),
	cmocka_unit_test(gpu_tomo_test),
	cmocka_unit_test(gpu_fit_test),
	cmocka_unit_test(gpu_muv_test),
	cmocka_unit_test(gpu_gs_test),
)
