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
#include "draw.h"
/**
   Plot GPU opd defined on loc with amplitude amp, if the figure is currently
   drawn. See draw_opdamp().

   @param[in] fig Figure category.
   @param[in] loc Coordinate of the points.
   @param[in] opd GPU OPD defined on loc.
   @param[in] stream Stream to copy in.
   @param[in] amp Amplitude defined on loc.
   @param[in] zlim Color range limit.
   @param[in] title Plot title.
   @param[in] xlabel x axis label.
   @param[in] ylabel y axis label.
   @param[in] format printf style format of the figure name, followed by arguments.
*/
void draw_opdamp_gpu(const char* fig, loc_t* loc, const curmat& opd, cudaStream_t stream,
	const dmat* amp, real zlim,
	const char* title, const char* xlabel, const char* ylabel,
	const char* format, ...){
	format2fn;
	if(draw_current(fig, fn)){
		dmat* tmp=NULL;
		cp2cpu(&tmp, opd, stream);
		draw_opdamp(fig, loc, tmp, amp, (plot_opts_t){.zlim=zlim, .title=title, .xlabel=xlabel, .ylabel=ylabel}, "%s", fn);
		dfree(tmp);
	}
}
/**
   Plot GPU psf divided by count as an image with color range [psfmin, 1], if
   the figure is currently drawn.

   @param[in] fig Figure category.
   @param[in] psf GPU PSF.
   @param[in] count Number of accumulations to normalize by.
   @param[in] stream Stream to copy in.
   @param[in] zlog Whether to plot in log scale.
   @param[in] psfmin Lower limit of the color range.
   @param[in] title Plot title.
   @param[in] xlabel x axis label.
   @param[in] ylabel y axis label.
   @param[in] format printf style format of the figure name, followed by arguments.
*/
void drawpsf_gpu(const char *fig, curmat &psf, int count, cudaStream_t stream, int zlog, real psfmin,
	const char *title, const char *xlabel, const char *ylabel,
	const char *format, ...){
	format2fn;
	if(draw_current(fig, fn)){
		dmat *psftemp=NULL;
		add2cpu(&psftemp, 0, psf, 1./count, stream);
		draw(fig, (plot_data){.image=psftemp},
			(plot_opts_t){.zlimpair={psfmin,1}, .zlog=zlog, .title=title, .xlabel=xlabel, .ylabel=ylabel}, "%s", fn);
		dfree(psftemp);
	}
}
/**
   Plot GPU real array psf divided by count as an image, if the figure is
   currently drawn.

   @param[in] fig Figure category.
   @param[in] psf GPU real array.
   @param[in] count Number of accumulations to normalize by.
   @param[in] stream Stream to copy in.
   @param[in] zlog Whether to plot in log scale.
   @param[in] title Plot title.
   @param[in] xlabel x axis label.
   @param[in] ylabel y axis label.
   @param[in] format printf style format of the figure name, followed by arguments.
*/
void curdraw_gpu(const char *fig, curmat &psf, int count, cudaStream_t stream, int zlog,
	const char* title, const char* xlabel, const char* ylabel,
	const char* format, ...){
	format2fn;
	if(draw_current(fig, fn)){
		dmat* psftemp=NULL;
		add2cpu(&psftemp, 0, psf, 1./count, stream);
		draw(fig, (plot_data){.image=psftemp}, (plot_opts_t){.zlog=zlog, .title=title, .xlabel=xlabel, .ylabel=ylabel}, "%s", fn);
		dfree(psftemp);
	}
}
/**
   Plot abs(psf)^2/count of GPU complex array psf as an image, if the figure
   is currently drawn.

   @param[in] fig Figure category.
   @param[in] psf GPU complex array.
   @param[in] count Number of accumulations to normalize by.
   @param[in] stream Stream to copy in.
   @param[in] zlog Whether to plot in log scale.
   @param[in] title Plot title.
   @param[in] xlabel x axis label.
   @param[in] ylabel y axis label.
   @param[in] format printf style format of the figure name, followed by arguments.
*/
void cucdraw_gpu(const char *fig, cucmat &psf, int count, cudaStream_t stream, int zlog,
	const char *title, const char *xlabel, const char *ylabel,
	const char *format, ...){
	format2fn;
	if(draw_current(fig, fn)){
		cmat *psftemp=NULL;
		cp2cpu(&psftemp, psf, stream);
		dmat *psfreal=NULL;
		cabs2_to(&psfreal, 0, psftemp, 1./count);
		draw(fig, (plot_data){.image=psfreal}, (plot_opts_t){.zlog=zlog, .title=title, .xlabel=xlabel, .ylabel=ylabel}, "%s", fn);
		dfree(psfreal);
		cfree(psftemp);
	}
}
