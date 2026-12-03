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
   \file parms_yaml.c

   Write parms_t in YAML format after setup_parms() and setup_parms_gpu() have
   read and processed the parameters, so that the values used in the simulation, which can differ
   from the .conf input due to checks and adjustments, are recorded. The
   struct writers are generated from maos/parms.h by scripts/parms2yaml.py
   into parms_yaml_gen.h. Values are in the internal units (e.g., radian
   instead of arcsec).
*/
#include "common.h"

/**
   Write a key of a block mapping.
*/
static void yaml_key(FILE *fp, int indent, const char *key){
	fprintf(fp, "%*s%s:", indent, "", key);
}
/**
   Write a floating point number as a YAML scalar.
*/
static void yaml_num(FILE *fp, double val){
	if(isnan(val)){
		fputs(".nan", fp);
	} else if(isinf(val)){
		fputs(val>0?".inf":"-.inf", fp);
	} else{
		fprintf(fp, "%.15g", val);
	}
}
static void yaml_int(FILE *fp, int val){
	fprintf(fp, " %d\n", val);
}
static void yaml_long(FILE *fp, long val){
	fprintf(fp, " %ld\n", val);
}
static void yaml_real(FILE *fp, real val){
	fputc(' ', fp);
	yaml_num(fp, val);
	fputc('\n', fp);
}
/**
   Write a string as a double quoted scalar, or ~ if NULL.
*/
static void yaml_str_flow(FILE *fp, const char *str){
	if(!str){
		fputc('~', fp);
		return;
	}
	fputc('"', fp);
	for(const char *c=str; *c; c++){
		switch(*c){
		case '"': fputs("\\\"", fp); break;
		case '\\': fputs("\\\\", fp); break;
		case '\n': fputs("\\n", fp); break;
		case '\t': fputs("\\t", fp); break;
		default: fputc(*c, fp);
		}
	}
	fputc('"', fp);
}
static void yaml_str(FILE *fp, const char *str){
	fputc(' ', fp);
	yaml_str_flow(fp, str);
	fputc('\n', fp);
}
static void yaml_strarr(FILE *fp, const char *const *arr, long n){
	fputs(" [", fp);
	for(long i=0; arr&&i<n; i++){
		if(i) fputs(", ", fp);
		yaml_str_flow(fp, arr[i]);
	}
	fputs("]\n", fp);
}
/**
   Write a dmat or lmat as a flow sequence: a vector as [a, b], a matrix as a
   list of rows, and NULL as ~.
*/
#define YAML_MAT_FLOW(fun, T, WRITE)\
static void fun(FILE *fp, const T *A){\
	if(!A){ fputc('~', fp); return; }\
	const int vec=(NX(A)==1||NY(A)==1);\
	fputc('[', fp);\
	for(long ix=0; ix<(vec?1:NX(A)); ix++){\
		if(ix) fputs(", ", fp);\
		if(!vec) fputc('[', fp);\
		const long n=vec?PN(A):NY(A);\
		for(long j=0; j<n; j++){\
			if(j) fputs(", ", fp);\
			WRITE(vec?P(A, j):P(A, ix, j));\
		}\
		if(!vec) fputc(']', fp);\
	}\
	fputc(']', fp);\
}
#define WRITE_D(v) yaml_num(fp, v)
#define WRITE_L(v) fprintf(fp, "%ld", (long)(v))
YAML_MAT_FLOW(yaml_dmat_flow, dmat, WRITE_D)
YAML_MAT_FLOW(yaml_lmat_flow, lmat, WRITE_L)
static void yaml_dmat(FILE *fp, const dmat *A){
	fputc(' ', fp);
	yaml_dmat_flow(fp, A);
	fputc('\n', fp);
}
static void yaml_lmat(FILE *fp, const lmat *A){
	fputc(' ', fp);
	yaml_lmat_flow(fp, A);
	fputc('\n', fp);
}
/**
   Write a dcell as a flow sequence of its elements in storage order.
*/
static void yaml_dcell(FILE *fp, const dcell *A){
	if(!A){
		fputs(" ~\n", fp);
		return;
	}
	fputs(" [", fp);
	for(long i=0; i<PN(A); i++){
		if(i) fputs(", ", fp);
		yaml_dmat_flow(fp, P(A, i));
	}
	fputs("]\n", fp);
}
/**
   Write the geometry of a map (not its values, which can be large).
*/
static void yaml_map(FILE *fp, const map_t *A){
	if(!A){
		fputs(" ~\n", fp);
		return;
	}
	fprintf(fp, " {nx: %ld, ny: %ld, dx: ", NX(A), NY(A));
	yaml_num(fp, A->dx);
	fputs(", dy: ", fp); yaml_num(fp, A->dy);
	fputs(", ox: ", fp); yaml_num(fp, A->ox);
	fputs(", oy: ", fp); yaml_num(fp, A->oy);
	fputs("}\n", fp);
}

#include "parms_yaml_gen.h"

/**
   Write parms in YAML format to a file.

   @param[in] parms The parameters after setup_parms() and setup_parms_gpu().
   @param[in] format The printf style format of the file name, followed by its arguments.
*/
void parms_yaml(const parms_t *parms, const char *format, ...){
	format2fn;
	FILE *fp=fopen(fn, "w");
	if(!fp){
		warning("Unable to open %s for writing\n", fn);
		return;
	}
	fputs("#Parameters used by maos after the checks and adjustments in setup_parms()\n"
		"#and setup_parms_gpu(),"
		" in internal units (e.g., radian). The .conf files contain the input.\n", fp);
	yaml_parms_t(fp, 0, parms, parms);
	fclose(fp);
}
