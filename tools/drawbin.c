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
#include <unistd.h>
#include "../aos/aos.h"

/**
   Print usage information.
*/
static void usage(){
	info("Usage:\n"
		"drawbin loc.bin\n"
		"drawbin loc.bin opd.bin\n"
		"drawbin map.bin\n"
	);
}
/**
   Plot OPDs or maps stored in bin files with drawdaemon. Usage:
   drawbin loc.bin, drawbin loc.bin opd.bin, or drawbin map.bin. Optional
   3rd and 4th arguments are the starting cell indices along x and y; at most
   20 cells are plotted along each dimension.

   @param[in] argc Number of command line arguments.
   @param[in] argv Command line arguments.
   @return 0 on completion.
*/
int main(int argc, char* argv[]){
	if(argc<2){
		usage();
		return 0;
	}
	/*use the parent pid so same bash session has the same drawdaemon. */
	draw_id=DRAW_ID_BIN;//getsid(0)+1e6;
	draw_direct=1;
	draw_single=-1;//disable draw_single support;
	/*launch scheduler if it is not already running. */
	dcell *arg1=0, *arg2=0;
	if(argc>1){
		arg1=dcellread("%s", argv[1]);
		if(!arg1){
			error("Unable to read %s\n", argv[1]);
		}else{
			info("%s is %ldx%ld\n", argv[1], arg1->nx, arg1->ny);
		}
	}
	if(argc>2){
		arg2=dcellread("%s",argv[2]);
		if(!arg2){
			error("Unable to read %s\n", argv[2]);
		}else{
			info("%s is %ldx%ld\n", argv[2], arg2->nx, arg2->ny);
		}
	}
	long mx=0;
	long my=0;
	if(argc>3){
		mx=strtol(argv[3], NULL, 10);
	}
	if(argc>4){
		my=strtol(argv[4], NULL, 10);
	}
	char *title1=argv[argc>2?2:1];
	char *title2=NULL;
	if((title2=strrchr(title1, '/'))){
		title1=title2+1;
	}
	if((title2=strrchr(title1, '.'))){
		title2[0]='\0';
	}
	char *figname=strndup(title1, 12);
	if(strlen(title1)>12){
		figname[9]='.';
		figname[10]='.';
		figname[11]='.';
		figname[12]='\0';
	}
	if(strlen(title1)>60){
		title1[60]='\0';
		title1[59]='.';
		title1[58]='.';
		title1[57]='.';
	}
	long nx=MAX(NX(arg1), arg2?NX(arg2):0); nx=MIN(nx, mx+20);
	long ny=MAX(NY(arg1), arg2?NY(arg2):0); ny=MIN(ny, my+20);
	int id=0;
	loc_t *loc_save=0;
	dmat* p1_save=0;
	for(long iy=my; iy<ny; iy++){
		for(long ix=mx; ix<nx; ix++){
			dmat *p1=PR(arg1, ix, iy);
			dmat *p2=arg2?PR(arg2, ix, iy):NULL;
			if(!p1 || (!p2 && (ix>=NX(arg1) || iy>=NY(arg1)))) continue;
			loc_t* loc=0;
			if(NY(p1)==2&&NX(p1)>2){//first parameter is loc
				if(p1==p1_save){
					loc=loc_save;
				}
				if(!loc){
					loc=loc_convert(dref(p1));
					if(!loc_save){
						loc_save=loc;
						p1_save=p1;
					}
				}
			}
			if(!p2){//single parameter
				if(loc){//is loc
					if(loc->nloc>100000){/*if too many points, we draw it. */
						draw_loc("loc", loc, (plot_opts_t){.title=title1, .xlabel="x", .ylabel="y"}, "%s[%02d]", figname, id++);
					} else{/*we plot individual points. */
						draw("loc", (plot_data){.loc=&loc},
							(plot_opts_t){.title=title1, .xlabel="x", .ylabel="y"}, "%s[%02d]", figname, id++);
					}
					if(loc!=loc_save){
						locfree(loc);
					}
				}else if(p1->nx>1 && p1->ny>1){//map
					map_t* data=map_convert(dref(p1));
					draw_map("map", data, (plot_opts_t){.title=title1, .xlabel="x", .ylabel="y"}, "%s[%02d]", figname, id++);
					mapfree(data);
				}else{
					dcell* c1=dcellnew(1, 1);
					P(c1, 0)=dref(p1);
					draw("points", (plot_data){.dc=c1}, (plot_opts_t){.title=title1, .xlabel="x", .ylabel="y"}, "%s[%02d]", figname, id++);
					dcellfree(c1);
				}
			}else{//two parameter
				if(loc&&p2&&p2->nx&&p2->ny){
					draw_opd("opd", loc, p2, (plot_opts_t){.title=title1, .xlabel="x", .ylabel="y"}, "%s[%02d]", figname, id++);
				}
			}
		}
	}
	if(loc_save){
		locfree(loc_save);
	}
	cellfree(arg2);
	cellfree(arg1);
	draw_final(1);
}

