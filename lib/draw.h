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
#ifndef AOS_LIB_DRAW_H
#define AOS_LIB_DRAW_H

#include "loc.h"
/**
   \file draw.h
   Contains functions for data visualization.
*/
extern int draw_id;
extern int draw_direct;
extern int draw_disabled;
extern int draw_single;
void draw_helper(void);
int draw_add(int fd);
void draw_final(int reuse);
int draw_current(const char* fig, const char* fn);
int draw_current_format(const char *fig, const char *format, ...) CHECK_ARG(2);

/**
   The data to plot with draw(): an image, points (loc), or lines (dc or dd), and optionally circles.
*/
typedef struct {
  //For 2-d images
  union{
    const dmat* image;//2-d image. real valued.
    const cmat* cimage;//2-d image. complex value. plot_opts_t.ctype determines how to convert to real value
  };
  //For lines or points
  dmat** dd;//array of dmat
  loc_t** loc;//2-d grid points to plot.
  const dcell* dc;//dcell. takes priority over dd
  int ngroup;///number of lines. 0: automatic
  int maxlen;///maximum nx to plot
  real dx;//spacing of x if only y is provided.
  const dmat *dxs;//spacing of x if only y is provided. one value per line. (if dx is not specified)
  //common for 2-d image or lines
  const dmat* cir;//circles to draw
} plot_data;
/**
   The options of a plot with draw() or the wrappers (draw_opd, etc.).
*/
typedef struct {
  //For 2-d images
  real zlim;//value limit is [-zlim, zlim] if zlimpair is not set. 0 for automatic.
  real zlimpair[2];//value limit min, max. Takes priority over zlim if set (different).
  int zlog;//Use log10 of value.
  int ctype; //how to convert cimage to image. 0: abs, 1: phase. 2: real, 3: imaginary.
  //For lines
  const char* xylog;//take log along x (xylog[0]=='y') and/or y (xylog[1]=='y')
  const int32_t* style;//line style
  const char* const* legend;//legends for lines
  //common for 2-d image or lines
  const real* limit;//manual xmin,xmax,ymin,ymax. The wrappers set it from the grid if not set.
  const char* title;//title of the plot
  const char* xlabel;//x axis label
  const char* ylabel;//y axis label
  int always;//1: always draw (do not check for active panel). Use for plots that are not updated every step.
} plot_opts_t;

int draw(const char* fig, const plot_data data, const plot_opts_t opts, const char* format, ...) CHECK_ARG(4);

int draw_map(const char *fig, const map_t *map, plot_opts_t opts, const char* format, ...) CHECK_ARG(4);
int draw_loc(const char *fig, loc_t *loc, plot_opts_t opts, const char* format, ...) CHECK_ARG(4);
int draw_opd(const char *fig, loc_t *loc, const dmat *opd, plot_opts_t opts, const char* format, ...) CHECK_ARG(5);
int draw_grad(const char* fig, loc_t* saloc, const dmat *saa, const dmat* grad, int grad2opd, int trs, plot_opts_t opts,
	const char* format, ...) CHECK_ARG(8);
int draw_opdamp(const char *fig, loc_t *loc, const dmat *opd, const dmat *amp, plot_opts_t opts, const char* format, ...) CHECK_ARG(6);
int draw_ints(const char *fig, const loc_t *saloc, const dcell *ints, plot_opts_t opts, const char* format, ...) CHECK_ARG(5);
#endif
