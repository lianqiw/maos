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

#include "segment.h"
/**
    Make the center of the segments of a segmented hexagonal pupil.

    @param[in] segment The segment configuration [1 dseg dgap dout din rocscale rotdeg]:
    1 (hexagonal), the segment vertex to vertex diameter (m), the gap between
    segments (m), the outer and inner (optional, default 0) pupil diameters (m),
    the radius of curvature of the mirror relative to 2*dout to scale the gap
    (optional, default 1), and the pupil rotation counterclockwise (degree,
    optional, default 0).
    @return The center (m) of each segment, nseg*2. NULL if the configuration is invalid.
*/
dmat *segment_centers(const dmat *segment){
    if(!segment || P(segment, 0)!=1 || PN(segment)<4 || P(segment, 3)<=0){
        warning("segment configuration is invalid.\n");
        dshow(segment, "segment");
        return NULL;
    }
    const real dseg=P(segment, 1);//vertex to vertex diameter
    const real dgap=P(segment, 2);
    const real dout=P(segment, 3);
    const real din=(PN(segment)>4 && P(segment, 4)<dout)?P(segment, 4):0;
    const real roc=2*dout*(PN(segment)>5?P(segment, 5):1); //radius of curvature of the mirror. used to scale dgap. default is 2*dout
    const real drot=PN(segment)>6?P(segment, 6)*M_PI/180.:0;//pupil rotation CCW
    
    const real dseg1=dseg+dgap*2/sqrt(3.);//vertex to vertex segment separation (along y)
    const real dseg2=dseg1*sqrt(3)*0.5;//edge to edge segment separation (along x)
    const real dseg3=0.75*dseg1;//height increase of stacked hexagons. (vertex on top)
    const real yr=dseg*0.5;//segment y radius, without gap
    const real xr=yr*sqrt(3)*0.5;//segment x radius, without gap
    const real routsq=dout*dout*0.25;
    const int rskip=(din<=0)?0:round((din+dseg1)*0.5/dseg3);
    const int rtot=round((dout-dseg1)*0.5/dseg3)+1;
    const int ntot=3*rtot*rtot-3*rtot+1;
    const int nskip=rskip==0?0:3*rskip*rskip-3*rskip+1;
    dmat *cents=dnew(ntot-nskip, 2);
    const real cs=cos(M_PI/3);
    const real ss=sin(M_PI/3);
    int ic=0;//segment counter
    real r=rskip*dseg2;
    if(rskip==0) ic+=1; //first ring has 1 segment
    dmat *edge=dnew(rtot, 2);
    //info("din=%g, dout=%g, rskip=%d, rtot=%d, nskip=%d, ntot=%d\n", din, dout, rskip, rtot, nskip, ntot);
    for(int ring=rskip+1; ring<rtot+1; ring++){//rings
        real x0=r*cs;
        real y0=r*ss;
        real dseg2r;
        if(roc>0 && isfinite(roc)){
            real dgap2=dgap*sqrt(1-pow(r/roc, 2));
            dseg2r=(dseg+dgap2*2/sqrt(3))*sqrt(3)*0.5;
        }else{
            dseg2r=dseg2;
        }
        r+=dseg2r;
        const int nxsave=edge->nx;
        edge->nx=ring-1;
        //create an edge
        for(int xsub=0; xsub<ring-1; xsub++){
            P(edge, xsub, 0)=x0-xsub*dseg2r;
            P(edge, xsub, 1)=y0;
        }
        for(int arot=0; arot<6; arot++){
            if(ic+ring-1>ntot-nskip){
                warning("segment_centers overflows. ic=%d, ring-1=%d, ntot-nskip=%d\n", ic, ring-1, ntot-nskip);
                break;
            }
            for(int xsub=0; xsub<ring-1; xsub++){
                real xc=fabs(P(edge, xsub, 0));
                real yc=fabs(P(edge, xsub, 1));
                real r1sq=(xc+xr)*(xc+xr)+yc*yc;
                real r2sq=xc*xc+(yc+yr)*(yc+yr);
                if(r1sq<routsq && r2sq<routsq){
                    P(cents, ic, 0)=P(edge, xsub, 0);
                    P(cents, ic, 1)=P(edge, xsub, 1);
                    ic++;
                }
            }
            //rotate the edge to the right angle
            if(arot<6) drotvec(edge, M_PI/3);
        }
        edge->nx=nxsave;
    
    }
    dresize(cents, ic, 2);
    dfree(edge);
    if(drot) drotvec(cents, drot);
    return cents;
}
/**
    Set the points of a map inside a hexagon (unrotated: vertices along y) to value.

    @param[in,out] A The map.
    @param[in] cx Center of the hexagon along x (m).
    @param[in] cy Center of the hexagon along y (m).
    @param[in] dseg Vertex to vertex diameter of the hexagon (m).
    @param[in] value The value to set.
*/
void segment_fill(map_t *A, real cx, real cy, real dseg, real value){
    const real ox=A->ox;
    const real oy=A->oy;
    const real dx=A->dx;
    //convert to unit spacing
    cx=(cx-ox)/dx;
    cy=(cy-oy)/dx;
    dseg=dseg/dx;
    const real dsegx=dseg*sqrt(3)/2;//edge to edge
    const real xthres=dsegx/2;//along x
    const real ythres=dseg/2;//along y
    int ix0=MAX(0, ceil(cx-xthres));
    int ix1=MIN(A->nx, floor(cx+xthres)+1);
    int iy0=MAX(0, ceil(cy-ythres));
    int iy1=MIN(A->ny, floor(cy+ythres)+1);
    const real slope=1./sqrt(3.);
    for(int ix=ix0; ix<ix1; ix++){
        real ixc=fabs(ix-cx);//x distance to center
        real ythres2=ythres/2+fabs(xthres-ixc)*slope;
        for (int iy=iy0; iy<iy1; iy++){
            real iyc=fabs(iy-cy);//y distance to center
            if(iyc<ythres2){
                P(A, ix, iy)=value;
            }
        }
    }
}
/**
    Set the points of a map in a hexagon to value, scaled by the fraction of
    the pixel inside the hexagon (gray pixels) at the edges. See segment_fill().

    @param[in,out] A The map.
    @param[in] cx Center of the hexagon along x (m).
    @param[in] cy Center of the hexagon along y (m).
    @param[in] dseg Vertex to vertex diameter of the hexagon (m).
    @param[in] value The value to set.
*/
void segment_fill_gray(map_t *A, real cx, real cy, real dseg, real value){
    const real ox=A->ox;
    const real oy=A->oy;
    const real dx=A->dx;
    //convert to unit spacing
    cx=(cx-ox)/dx;
    cy=(cy-oy)/dx;
    dseg=dseg/dx;
    const real dsegx=dseg*sqrt(3)/2;//edge to edge
    const real xthres=dsegx/2;//along x
    const real ythres=dseg/2;//along y
    int ix0=MAX(0, floor(cx-xthres-0.5));
    int ix1=MIN(A->nx, ceil(cx+xthres+0.5)+1);
    int iy0=MAX(0, floor(cy-ythres-0.5));
    int iy1=MIN(A->ny, ceil(cy+ythres+0.5)+1);
    const real slope=1./sqrt(3.);
    const real xedge=0.5;
    const real yedge=slope;//project distance to slanted edge to y axis 
    for(int ix=ix0; ix<ix1; ix++){
        real ixc=fabs(ix-cx);//x distance to center
        real xwt=1;
        if(ixc+xedge<=xthres){
            xwt=1;
        }else if(ixc>=xthres+xedge){
            xwt=0; continue;
        }else{
            xwt=1-fabs(ixc-xthres)/xedge;
        }
        real ythres2=ythres/2+fabs(xthres-ixc)*slope;
        for (int iy=iy0; iy<iy1; iy++){
            real iyc=fabs(iy-cy);//y distance to center
            real ywt=1;
            if(iyc+yedge<ythres2){
                ywt=1;
            }else if(iyc>ythres2+yedge){
                ywt=0; continue;
            }else{
                ywt=1-fabs(iyc-ythres2)/yedge;
            }
            P(A, ix, iy)=value*xwt*ywt;
        }
    }
}
/**
    Make the amplitude of a segmented pupil on a map.

    @param[in] segment The segment configuration. See segment_centers().
    @param[in] dx Sampling of the map (m).
    @param[in] nx Size of the map along x. 0: to cover the pupil.
    @param[in] ny Size of the map along y. 0: to cover the pupil.
    @param[in] gray Use gray pixels at the edges of the segments.
    @return The amplitude (1 in the segments). NULL if the configuration is invalid.
*/
map_t *segment_amp(const dmat *segment, real dx, int nx, int ny, int gray){
    if(!segment || P(segment, 0)!=1 || PN(segment)<4 || P(segment, 3)<=0){
        warning("segment configuration is invalid.\n");
        return NULL;
    }
    dmat *cents=segment_centers(segment);
    const real dseg=P(segment, 1);
    const real dout=P(segment, 3);
    const real drot=PN(segment)>6?P(segment, 6)*M_PI/180.:0;
    if(drot){
        drotvec(cents, -drot);//undo rotation
    }
    if(!nx || !ny){
        nx=nextfftsize(dout/dx);
        ny=nextfftsize(dout/dx);
    }
    map_t *opd=mapnew(nx, ny, dx, dx);
    for(int iseg=0; iseg<NX(cents); iseg++){
        if(gray){
            segment_fill_gray(opd, P(cents, iseg, 0), P(cents, iseg, 1), dseg, 1);
        }else{
            segment_fill(opd, P(cents, iseg, 0), P(cents, iseg, 1), dseg, 1);
        }
    }
    if(drot){
        dmaprot(opd, drot);//pupil rotation
    }
    return opd;
}
/**
    Make the transpose of segment_ptt(). Faster, but not accurate when there is
    a rotation (other than multiples of 90 degrees) due to interpolation.*/
static dsp *segment_ptt_trans(const dmat *segment, real dx, int nx, int ny){
    if(!segment || P(segment, 0)!=1 || PN(segment)<4 || P(segment, 3)<=0){
        warning("segment configuration is invalid.\n");
        return NULL;
    }
    dmat *cents=segment_centers(segment);
    const real dseg=P(segment, 1);
    const real dout=P(segment, 3);
    const real drot=PN(segment)>6?P(segment, 6)*M_PI/180.:0;
    dmat *cents2=NULL;//unrotated cents
    if(drot){
        cents2=ddup(cents);
        drotvec(cents2, -drot);//undo rotation
    }else{
        cents2=dref(cents);
    }
    if(!nx || !ny){
        nx=nextfftsize(dout/dx);
        ny=nextfftsize(dout/dx);
    }
    map_t *opd=mapnew(nx, ny, dx, dx);

    int iseg=0;
    segment_fill(opd, P(cents2, iseg, 0), P(cents2, iseg, 1), dseg, iseg+1);
    const int nzseg=floor(dsum(DMAT(opd))*1.1);//number of non-zeros per segment
    const int nseg=NX(cents);
    for(iseg=1; iseg<nseg; iseg++){
        segment_fill(opd, P(cents2, iseg, 0), P(cents2, iseg, 1), dseg, iseg+1);
    }
    if(drot){
        dmaprot(opd, drot);
    }
    dsp *ptt=dspnew(3*nseg, nx*ny, nzseg*nseg*3);//transposed version first
    spint *pp=ptt->pp;
    spint *pi=ptt->pi;
    real *px=ptt->px;
    long count=0;    
    const real ox=opd->ox;
    const real oy=opd->oy;
    const real ss=sin(drot);
    const real cs=cos(drot);
    for(int iy=0; iy<ny; iy++){
        for(int ix=0; ix<nx; ix++){
            real v=(int)round(P(opd, ix, iy));
            if(fabs(P(opd, ix, iy)-v)<1e-6){
                P(opd, ix, iy)=v;
            }else{
                P(opd, ix, iy)=0;
            }
        }
    }

    for(int iy=0; iy<ny; iy++){
        for(int ix=0; ix<nx; ix++){
            pp[ix+iy*nx]=count;
            iseg=(int)P(opd, ix, iy)-1;
            if(iseg>=0 && iseg<nseg){
                real cx=(ix*dx)+ox-P(cents, iseg, 0);
                real cy=(iy*dx)+oy-P(cents, iseg, 1);
                pi[count]=iseg;//piston
                px[count]=1;
                count++;
                pi[count]=iseg+nseg;//tip
                px[count]=cx*cs+cy*ss;
                count++;
                pi[count]=iseg+nseg*2;//tilt
                px[count]=cx*(-ss)+cy*cs;
                count++;
            }
        }
    }
    pp[nx*ny]=count;
    if(count>ptt->nzmax){
        error("overflow\n");
    }
    dspsetnzmax(ptt, count);
    dfree(cents);
    dfree(cents2);
    mapfree(opd);
    return ptt;
}
/**
    Make the piston/tip/tilt modes of each segment of a segmented pupil on a map.

    @param[in] segment The segment configuration. See segment_centers().
    @param[in] dx Sampling of the map (m).
    @param[in] nx Size of the map along x. 0: to cover the pupil.
    @param[in] ny Size of the map along y. 0: to cover the pupil.
    @return The modes, (nx*ny)*(3*nseg). NULL if the configuration is invalid.
*/
dsp *segment_ptt(const dmat *segment, real dx, int nx, int ny){
    if(!segment || P(segment, 0)!=1 || PN(segment)<4 || P(segment, 3)<=0){
        warning("segment configuration is invalid.\n");
        return NULL;
    }
    const real drot=PN(segment)>6?P(segment, 6)*M_PI/180.:0;
    if(fabs(remainder(drot, M_PI/2))<1e-5){//faster for multiples of 90 degrees (including negative)
        dsp *ptt_t=segment_ptt_trans(segment, dx, nx, ny);
        dsp *ptt=dsptrans(ptt_t);
        dspfree(ptt_t);
        return ptt;
    }
    dmat *cents=segment_centers(segment);
    const real dseg=P(segment, 1);
    const real dout=P(segment, 3);
    dmat *cents2=NULL;//unrotated cents
    if(drot){
        cents2=ddup(cents);
        drotvec(cents2, -drot);//undo rotation
    }else{
        cents2=dref(cents);
    }
    if(!nx || !ny){
        nx=nextfftsize(dout/dx);
        ny=nextfftsize(dout/dx);
    }
    map_t *opd=mapnew(nx, ny, dx, dx);

    int iseg=0;
    segment_fill(opd, P(cents2, iseg, 0), P(cents2, iseg, 1), dseg, 1);
    const int nzseg=floor(dsum(DMAT(opd))*1.1);//number of non-zeros per segment
    const int nseg=NX(cents);
    if(drot){
        dmaprot(opd, drot);
    }
    dsp *ps=dspnew(nx*ny, nseg, nzseg*nseg);//transposed version first
    dsp *tx=dspnew(nx*ny, nseg, nzseg*nseg);//transposed version first
    dsp *ty=dspnew(nx*ny, nseg, nzseg*nseg);//transposed version first
    long count=0;    
    const real ox=opd->ox;
    const real oy=opd->oy;
    const real ss=sin(drot);
    const real cs=cos(drot);

    for(iseg=0; iseg<nseg; iseg++){
        ps->pp[iseg]=count;
        tx->pp[iseg]=count;
        ty->pp[iseg]=count;
        dzero(DMAT(opd));
        segment_fill(opd, P(cents2, iseg, 0), P(cents2, iseg, 1), dseg, 1);
        if(drot){
            dmaprot(opd, drot);
        }
        for(int iy=0; iy<ny; iy++){
            for(int ix=0; ix<nx; ix++){
                if(P(opd, ix, iy)>0.5){//don't use >= to avoid double counting
                    real cx=(ix*dx)+ox-P(cents, iseg, 0);
                    real cy=(iy*dx)+oy-P(cents, iseg, 1);
                    ps->pi[count]=ix+nx*iy;
                    tx->pi[count]=ix+nx*iy;
                    ty->pi[count]=ix+nx*iy;

                    ps->px[count]=1;
                    tx->px[count]=   cs*cx+ss*cy;
                    ty->px[count]=(-ss)*cx+cs*cy;
                    count++;
                }
            }
        }
    }
    ps->pp[nseg]=count;
    tx->pp[nseg]=count;
    ty->pp[nseg]=count;
    if(count>ps->nzmax){
        error("overflow\n");
    }
    dspsetnzmax(ps, count);
    dspsetnzmax(tx, count);
    dspsetnzmax(ty, count);
    dfree(cents);
    dfree(cents2);
    mapfree(opd);
    dsp* tmp=dspcat(ps, tx, 1);
    dspfree(ps);
    dspfree(tx);
    dsp* ptt=dspcat(tmp, ty, 1);
    dspfree(tmp);
    dspfree(ty);
    return ptt;
}
/**
    Generate piston/tip/tilt modes of segments on the points of loc. Points in
    the gaps or outside of the segments have no entries. Tip and tilt are along
    the x and y axis of the (rotated) segments with unit slope.

    @param[in] segment The segment configuration. See segment_centers().
    @param[in] loc The points to evaluate the modes on.
    @return nloc*(3*nseg) sparse matrix with columns of piston of all segments, followed by tip and then tilt; the caller frees it.
*/
dsp *segment_ptt_loc(const dmat *segment, const loc_t *loc){
    if(!loc || !loc->nloc) return NULL;
    dmat *cents=segment_centers(segment);
    if(!cents) return NULL;
    const real dseg=P(segment, 1);
    const real drot=PN(segment)>6?P(segment, 6)*M_PI/180.:0;
    const real cs=cos(drot);
    const real ss=sin(drot);
    const long nseg=NX(cents);
    const long nloc=loc->nloc;
    //work in the unrotated frame of the segments
    drotvec(cents, -drot);
    dmat *uv=dnew(nloc, 2);
    for(long iloc=0; iloc<nloc; iloc++){
        P(uv, iloc, 0)= cs*loc->locx[iloc]+ss*loc->locy[iloc];
        P(uv, iloc, 1)=-ss*loc->locx[iloc]+cs*loc->locy[iloc];
    }
    const real dx=loc->dx;
    real umin, umax, vmin, vmax;
    dvecmaxmin(PCOL(uv, 0), nloc, &umax, &umin);
    dvecmaxmin(PCOL(uv, 1), nloc, &vmax, &vmin);
    //map of segment index (starting from 1) on the grid of loc
    map_t *label=mapnew((long)ceil((umax-umin)/dx)+3, (long)ceil((vmax-vmin)/dx)+3, dx, dx);
    label->ox=umin-dx;
    label->oy=vmin-dx;
    for(long iseg=0; iseg<nseg; iseg++){
        segment_fill(label, P(cents, iseg, 0), P(cents, iseg, 1), dseg, iseg+1);
    }
    dsp *ht=dspnew(3*nseg, nloc, 3*nloc);//transpose of the result
    spint *pp=ht->pp;
    spint *pi=ht->pi;
    real *px=ht->px;
    long count=0;
    for(long iloc=0; iloc<nloc; iloc++){
        pp[iloc]=count;
        const real u=P(uv, iloc, 0);
        const real v=P(uv, iloc, 1);
        const long ix=lround((u-label->ox)/dx);
        const long iy=lround((v-label->oy)/dx);
        const long iseg=(ix>=0 && ix<NX(label) && iy>=0 && iy<NY(label))?(long)lround(P(label, ix, iy))-1:-1;
        if(iseg>=0 && iseg<nseg){
            pi[count]=iseg;//piston
            px[count]=1;
            count++;
            pi[count]=iseg+nseg;//tip
            px[count]=u-P(cents, iseg, 0);
            count++;
            pi[count]=iseg+nseg*2;//tilt
            px[count]=v-P(cents, iseg, 1);
            count++;
        }
    }
    pp[nloc]=count;
    dspsetnzmax(ht, count);
    dsp *h=dsptrans(ht);
    dspfree(ht);
    mapfree(label);
    dfree(uv);
    dfree(cents);
    return h;
}
/**
    Rotate a segment configuration (see segment_centers()) counterclockwise by adding to
    its rotation. The optional values that are not set take their default.

    @param[in] segment The segment configuration.
    @param[in] rot The rotation (radian).
    @return The rotated configuration, 7*1. Newly allocated.
*/
dmat *segment_rotate(const dmat *segment, real rot){
    dmat *out=ddup(segment);
    if(rot){
        const long n=PN(out);
        if(n<7){
            dresize(out, 7, 1);
            for(long i=n; i<6; i++){//fill optional values with their defaults
                P(out, i)=(i==5)?1:0;
            }
            P(out, 6)=0;
        }
        P(out, 6)+=rot*180./M_PI;
    }
    return out;
}
