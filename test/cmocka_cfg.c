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
/*
  Tests of the configuration parser aos/readcfg.c. Entries are supplied as
  key=value strings, the same way maos passes command line overrides. A few
  tests read existing .conf files from the source tree (read only). The
  parser has global state, so each test ends with close_config(), which also
  checks for unused entries.
*/
#include "../aos/aos.h"
#include "unittest.h"

#define CONFDIR SRCDIR "/config/maos"

/*close the configuration without saving and return whether error() was called.*/
static int close_check(void){
	signal_caught=0;
	close_config("%s", "");
	int ans=signal_caught==SIGUSR2;
	signal_caught=0;
	return ans;
}

/** Scalars, strings, arrays and matrices supplied in a single string. */
static void cfg_basic(void **state){
	(void)state;
	open_config("sim.a=3 sim.b=2.5e-3 sim.s='hello world' sim.e= powfs1.n=7 "
		"arr=[1 2 3] darr=[1.5,2.5] mat=[1 2 3;4 5 6] sarr=[\"ab\",\"c d\",e] sarr2=['x y'] expr=2*[1 2]+1 neg=-4", 0);
	assert_int_equal(readcfg_peek("sim.a"), 1);
	assert_int_equal(readcfg_peek("sim.none"), 0);
	assert_int_equal(readcfg_peek_n("arr"), 3);
	assert_int_equal(readcfg_peek_n("darr"), 2);
	assert_int_equal(readcfg_peek_n("sim.a"), 1);
	//readcfg_peek_n() only recognizes double quoted string arrays.
	assert_int_equal(readcfg_peek_n("sarr"), 3);
	assert_int_equal(readcfg_peek_n("sim.none"), 0);
	//direct string entries have priority 1
	assert_int_equal(readcfg_peek_priority("sim.a"), 1);
	assert_int_equal(readcfg_peek_priority("sim.none"), 0);
	assert_true(readcfg_peek_index("sim.b")>readcfg_peek_index("sim.a"));
	assert_int_equal(readcfg_peek_index("sim.none"), 0);

	assert_int_equal(readcfg_int("sim.a"), 3);
	assert_float_equal(readcfg_dbl("sim.b"), 2.5e-3, 1e-15);
	assert_int_equal(readcfg_int("powfs%d.n", 1), 7);
	assert_int_equal(readcfg_int("neg"), -4);
	char *str=readcfg_str("sim.s");
	assert_string_equal(str, "hello world");
	free(str);
	assert_null(readcfg_str("sim.e"));//empty value
	int *iarr=NULL;
	assert_int_equal(readcfg_intarr(&iarr, 0, 0, "arr"), 3);
	assert_int_equal(iarr[0], 1);
	assert_int_equal(iarr[2], 3);
	free(iarr);
	real *darr=NULL;
	assert_int_equal(readcfg_dblarr(&darr, 2, 0, "darr"), 2);
	assert_float_equal(darr[1], 2.5, 0);
	free(darr);
	//columns are separated by semi-colon
	dmat *m=readcfg_dmat(0, 0, "mat");
	assert_int_equal(NX(m), 3);
	assert_int_equal(NY(m), 2);
	assert_float_equal(P(m, 0, 1), 4, 0);
	assert_float_equal(P(m, 2, 0), 3, 0);
	dfree(m);
	lmat *l=readcfg_lmat(0, 0, "expr");
	assert_int_equal(PN(l), 2);
	assert_int_equal(P(l, 0), 3);
	assert_int_equal(P(l, 1), 5);
	lfree(l);
	char **sarr=NULL;
	int ns=readcfg_strarr(&sarr, 0, 0, "sarr");
	assert_int_equal(ns, 3);
	assert_string_equal(sarr[0], "ab");
	assert_string_equal(sarr[1], "c d");
	assert_string_equal(sarr[2], "e");
	for(int i=0; i<ns; i++) free(sarr[i]);
	free(sarr);
	//preallocated with relax
	char *sarr2[2]={NULL, NULL};
	char **psarr2=sarr2;
	assert_int_equal(readcfg_strarr(&psarr2, 2, 1, "sarr2"), 2);
	assert_string_equal(sarr2[0], "x y");
	assert_string_equal(sarr2[1], "x y");
	free(sarr2[0]); free(sarr2[1]);
	//missing keys
	assert_null(readcfg_dmat(0, 0, "sim.none"));
	assert_null(readcfg_lmat(0, 0, "sim.none"));
	assert_null(readcfg_str("sim.none"));
	assert_int_equal(readcfg_int("sim.none"), 0);
	assert_float_equal(readcfg_dbl("sim.none"), 0, 0);
	readcfg_ignore("sim.none");//no error
	//all keys are used
	assert_int_equal(close_check(), 0);
	//after close, nothing is left
	assert_int_equal(readcfg_peek("sim.a"), 0);
}

/** relax: fewer entries are filled with the last value. */
static void cfg_relax(void **state){
	(void)state;
	open_config("one=[2] two=[1 2] one2=[5] two2=[3 4] one3=7 two3=[1 2] two4=[1 2]", 0);
	real *d=NULL;
	assert_int_equal(readcfg_dblarr(&d, 3, 1, "one"), 3);
	assert_float_equal(d[0], 2, 0);
	assert_float_equal(d[2], 2, 0);
	free(d);
	int *i=NULL;
	assert_int_equal(readcfg_intarr(&i, 4, 2, "two"), 4);
	assert_int_equal(i[1], 2);
	assert_int_equal(i[3], 2);
	free(i);
	dmat *m=readcfg_dmat(3, 1, "one2");
	assert_int_equal(PN(m), 3);
	assert_float_equal(P(m, 2), 5, 0);
	dfree(m);
	m=readcfg_dmat(4, 2, "two2");
	assert_int_equal(PN(m), 4);
	assert_float_equal(P(m, 3), 4, 0);
	dfree(m);
	lmat *l=readcfg_lmat(2, 1, "one3");
	assert_int_equal(PN(l), 2);
	assert_int_equal(P(l, 1), 7);
	lfree(l);
	//relax=1 does not allow 2 of 3 entries.
	signal_caught=0;
	d=NULL;
	readcfg_dblarr(&d, 3, 1, "two3");
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	free(d);
	//relax=0 needs all entries
	l=readcfg_lmat(3, 0, "two4");
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	lfree(l);
	assert_int_equal(close_check(), 0);
}

/** The entry read last wins, whatever its level, which only says whether it is set by the user. */
static void cfg_priority(void **state){
	(void)state;
	open_config("x=1 y=[1]", 0);//level 1 (string entries get one more than given)
	open_config("x=2", 0);//later: overrides
	open_config("x=3", -1);//later, lower level: also overrides, and gives its level
	assert_int_equal(readcfg_peek_priority("x"), 0);
	open_config("y=[5]", 4);//level 5
	assert_int_equal(readcfg_peek_priority("y"), 5);
	open_config("y=[6]", 0);//later: overrides
	assert_int_equal(readcfg_peek_priority("y"), 1);
	const int iy=readcfg_peek_index("y");
	open_config("y=[6]", 4);//the same value again: it moves to the new position, but keeps its level
	assert_int_equal(readcfg_peek_priority("y"), 1);
	assert_true(readcfg_peek_index("y")>iy);
	assert_int_equal(readcfg_int("x"), 3);
	dmat *y=readcfg_dmat(1, 0, "y");
	assert_float_equal(P(y, 0), 6, 0);
	dfree(y);
	//a base is placed before the entries read so far, which override it (skyc completes a partial file with maos.conf)
	open_config("b=2", 0);
	open_config_base("b=5 c=4", 0);
	assert_int_equal(readcfg_int("b"), 2);
	assert_int_equal(readcfg_int("c"), 4);
	//leading slashes and spaces are skipped. Empty strings are ignored.
	open_config(" //z=9", 0);
	open_config("   ", 0);
	open_config("", 0);
	open_config(NULL, 0);
	assert_int_equal(readcfg_int("z"), 9);
	//a single leading / is kept: an absolute file name
	open_config(CONFDIR "/dm/dm_single.conf", 0);
	assert_int_equal(readcfg_peek_n("dm.ht"), 1);
	readcfg_ignore("dm.ht");
	assert_int_equal(close_check(), 0);
}

/** Anything after # is a comment, as the ##override mark of maos_recent.conf. */
static void cfg_comment(void **state){
	(void)state;
	open_config("a=1 #x\nb=[2 3] ##override\n##c=4\n#d=5", 0);
	assert_int_equal(readcfg_int("a"), 1);
	assert_int_equal(readcfg_peek_n("b"), 2);
	readcfg_ignore("b");
	assert_int_equal(readcfg_peek("c"), 0);
	assert_int_equal(readcfg_peek("d"), 0);
	assert_int_equal(close_check(), 0);
}

/** Ignoring by a pattern skips the entries set by the user, which are found by readcfg_unused_match(). */
static void cfg_unused(void **state){
	(void)state;
	open_config("powfs0.llt.d=1 llt.focus=2 lltx=3", -1);//priority 0: default
	open_config("powfs1.llt.d=4 powfs1.llt.ox=[0]", 0);//priority 1: set by the user
	assert_int_equal(readcfg_int("powfs1.llt.d"), 4);
	readcfg_ignore_match("powfs*.llt.*");
	readcfg_ignore_match("llt.*");
	char *key=readcfg_unused_match("powfs%d.llt.*", 1);
	assert_string_equal(key, "powfs1.llt.ox");//the used one is skipped
	free(key);
	assert_null(readcfg_unused_match("powfs0.llt.*"));//ignored default
	readcfg_ignore("powfs1.llt.ox");
	assert_null(readcfg_unused_match("*llt.*"));//"lltx": no dot after llt
	readcfg_ignore("lltx");
	assert_null(readcfg_unused_match("*"));
	assert_int_equal(close_check(), 0);
	//all are listed
	open_config("powfs2.llt.d=1 powfs2.llt.focus=2", 0);
	key=readcfg_unused_match("powfs2.llt.*");
	assert_string_equal(key, "powfs2.llt.d, powfs2.llt.focus");
	free(key);
	//close_config() lists all unrecognized entries, then errors once
	assert_int_equal(close_check(), 1);
}

/** += appends to and -= removes from arrays. */
static void cfg_append(void **state){
	(void)state;
	open_config("v=[1 2] w=[] u=[1 2 3 4] s=abc t=[1]", 0);
	open_config("v+=[3 4]", 0);
	open_config("w+=[5]", 0);
	open_config("u-=[3 4]", 0);
	assert_int_equal(readcfg_peek_priority("v"), 1);//+= gives the level of the entry
	dmat *v=readcfg_dmat(0, 0, "v");
	assert_int_equal(PN(v), 4);
	assert_float_equal(P(v, 3), 4, 0);
	dfree(v);
	dmat *w=readcfg_dmat(0, 0, "w");
	assert_int_equal(PN(w), 1);
	assert_float_equal(P(w, 0), 5, 0);
	dfree(w);
	dmat *u=readcfg_dmat(0, 0, "u");
	assert_int_equal(PN(u), 2);
	assert_float_equal(P(u, 1), 2, 0);
	dfree(u);
	//invalid append or removal
	signal_caught=0;
	open_config("s+=[1]", 0);//old value is not an array
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	open_config("t+=2", 0);//new value is not an array
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	open_config("t-=[9]", 0);//not at the end
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	char *s=readcfg_str("s");
	assert_string_equal(s, "abc");
	free(s);
	dmat *t=readcfg_dmat(0, 0, "t");
	assert_int_equal(PN(t), 1);
	dfree(t);
	assert_int_equal(close_check(), 0);
}

/** An entry with the index after the first component (powfs1.dsa) overrides one element of an array. */
static void cfg_elem(void **state){
	(void)state;
	open_config("powfs.dsa=[1 2 3] powfs.n=[1 2 3] powfs.s=[a,b,c] powfs.l=[1 2 3] powfs.d=[1 2 3] powfs.r=[4] powfs.f=[1 2 3]", 0);
	open_config("powfs.e=[1 2 3]", 3);//a higher level than the overrides, read before them: they apply
	open_config("powfs1.dsa=20 powfs0.n=10 powfs2.s='x y' powfs0.l=7 powfs1.r=5 powfs1.e=9 powfs0.f=[1 2]", 0);
	open_config("powfs1.d=6", 0);
	open_config("powfs.d=[4 5 6]", 0);//read later than powfs1.d: replaces it (with a warning)
	open_config("powfs2.d=1/4", 0);//entered later than the array: applies
	real *dsa=NULL; int *n=NULL; char **s=NULL; real *e=NULL;
	assert_int_equal(readcfg_dblarr(&dsa, 3, 0, "powfs.dsa"), 3);
	assert_float_equal(dsa[0], 1, 0);
	assert_float_equal(dsa[1], 20, 0);
	assert_float_equal(dsa[2], 3, 0);
	assert_int_equal(readcfg_intarr(&n, 3, 0, "powfs.n"), 3);
	assert_int_equal(n[0], 10);
	assert_int_equal(n[1], 2);
	assert_int_equal(readcfg_strarr(&s, 3, 0, "powfs.s"), 3);
	assert_string_equal(s[1], "b");
	assert_string_equal(s[2], "x y");
	lmat *l=readcfg_lmat(3, 0, "powfs.l");
	assert_int_equal(P(l, 0), 7);
	dmat *d=readcfg_dmat(3, 0, "powfs.d");
	assert_float_equal(P(d, 1), 5, 0);
	assert_float_equal(P(d, 2), 0.25, 1e-15);
	//filled by relax, then overridden
	dmat *r=readcfg_dmat(2, 1, "powfs.r");
	assert_float_equal(P(r, 0), 4, 0);
	assert_float_equal(P(r, 1), 5, 0);
	assert_int_equal(readcfg_dblarr(&e, 3, 0, "powfs.e"), 3);
	assert_float_equal(e[1], 9, 0);
	//only a single value is accepted
	signal_caught=0;
	dmat *f=readcfg_dmat(3, 0, "powfs.f");
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	free(dsa); free(n); free(e); free_strarr(s, 3);
	lfree(l); dfree(d); dfree(r); dfree(f);
	assert_int_equal(close_check(), 0);
	//an override that no array read uses (out of range) is not recognized
	open_config("powfs.dsa=[1 2] powfs2.dsa=3", 0);
	dsa=NULL;
	assert_int_equal(readcfg_dblarr(&dsa, 2, 0, "powfs.dsa"), 2);
	free(dsa);
	assert_int_equal(close_check(), 1);
}

/** Blocks (powfs.new=name ... powfs.end) define one element of each powfs.* array. */
static void cfg_block(void **state){
	(void)state;
	//defaults, as in powfs_common.conf
	open_config("powfs.dsa=[0]\npowfs.lo=[0]\npowfs.s=[\"\"]\npowfs.t=[1]\nwfs.thetax=[]\nwfs.thetay=[]", 0);
	open_config("powfs.new=ngs\npowfs.dsa=-1\npowfs.w=[0.5 0.7]\npowfs.s=abc\nwfs.thetax=[0]\nwfs.thetay=[0]\npowfs.end=\n"
		"powfs.new=tt\npowfs.dsa=0.5\npowfs.dsa=-2\npowfs.lo=1\npowfs.w=[1]\npowfs.nwfs=2\nwfs.thetax=[1 2]\nwfs.thetay=[3 4]\npowfs.end=", 0);
	assert_int_equal(readcfg_peek_n("powfs.dsa"), 2);
	assert_int_equal(readcfg_peek_n("wfs.thetax"), 3);
	real *dsa=NULL; int *lo=NULL; char **s=NULL; real *t=NULL;
	assert_int_equal(readcfg_dblarr(&dsa, 2, 0, "powfs.dsa"), 2);
	assert_float_equal(dsa[0], -1, 0);
	assert_float_equal(dsa[1], -2, 0);//the later value in the block
	assert_int_equal(readcfg_intarr(&lo, 2, 0, "powfs.lo"), 2);
	assert_int_equal(lo[0], 0);//default
	assert_int_equal(lo[1], 1);
	assert_int_equal(readcfg_strarr(&s, 2, 0, "powfs.s"), 2);
	assert_string_equal(s[0], "abc");
	assert_null(s[1]);
	assert_int_equal(readcfg_dblarr(&t, 2, 0, "powfs.t"), 2);//not set in blocks: the single value is used for all
	assert_float_equal(t[1], 1, 0);
	dmat *w=readcfg_dmat(0, 0, "powfs.w");//concatenated
	assert_int_equal(PN(w), 3);
	assert_float_equal(P(w, 2), 1, 0);
	dmat *x=readcfg_dmat(3, 0, "wfs.thetax");
	assert_float_equal(P(x, 2), 2, 0);
	lmat *nwfs=readcfg_lmat(0, 0, "powfs.nwfs");//set only in block tt and no default
	(void)nwfs;
	signal_caught=0;//error is expected
	free(dsa); free(lo); free(t); free_strarr(s, 2); dfree(w); dfree(x); lfree(nwfs);
	readcfg_ignore("wfs.thetay");
	assert_int_equal(close_check(), 0);

	//an array set after the blocks overrides them; an element set later overrides that.
	open_config("powfs.dsa=[0]\nwfs.thetax=[]\npowfs.new=a\npowfs.dsa=1\nwfs.thetax=[1]\npowfs.end=\npowfs.new=b\npowfs.dsa=2\nwfs.thetax=[2]\npowfs.end=", 0);
	open_config("powfs.dsa=[5 6]\nwfs.thetax=[7 8]", 0);
	open_config("powfs1.dsa=9", 0);
	dsa=NULL;
	assert_int_equal(readcfg_dblarr(&dsa, 2, 0, "powfs.dsa"), 2);
	assert_float_equal(dsa[0], 5, 0);
	assert_float_equal(dsa[1], 9, 0);
	x=readcfg_dmat(2, 0, "wfs.thetax");
	assert_float_equal(P(x, 0), 7, 0);
	free(dsa); dfree(x);
	assert_int_equal(close_check(), 0);

	//the same, with the element set later to the value it has in its block: it still overrides the array
	open_config("powfs.dsa=[0]\npowfs.new=a\npowfs.dsa=1\npowfs.end=\npowfs.new=b\npowfs.dsa=2\npowfs.end=", 0);
	open_config("powfs.dsa=[5 6]", 0);
	open_config("powfs1.dsa=2", 0);
	dsa=NULL;
	assert_int_equal(readcfg_dblarr(&dsa, 2, 0, "powfs.dsa"), 2);
	assert_float_equal(dsa[0], 5, 0);
	assert_float_equal(dsa[1], 2, 0);
	free(dsa);
	assert_int_equal(close_check(), 0);

	//reset removes the blocks; a file included in a block adds its values (its own new/end are ignored).
	open_config("powfs.dsa=[0]\npowfs.new=a\npowfs.dsa=1\npowfs.end=\npowfs.reset=\n"
		"powfs.new=b\npowfs.dsa=2\npowfs.new=c\npowfs.dsa=3\npowfs.end=\npowfs.end=", 0);
	//the nested new/end are only ignored in an included file: here they are errors
	signal_caught=0;
	close_check();
	open_config("powfs.dsa=[0]\npowfs.new=a\npowfs.dsa=1\npowfs.end=\npowfs.reset=\npowfs.new=b\npowfs.dsa=2\npowfs.end=", 0);
	assert_int_equal(readcfg_peek_n("powfs.dsa"), 1);
	dsa=NULL;
	assert_int_equal(readcfg_dblarr(&dsa, 1, 0, "powfs.dsa"), 1);
	assert_float_equal(dsa[0], 2, 0);
	free(dsa);
	assert_int_equal(close_check(), 0);

	//a key of a file loaded with the prefix of a block (as powfs0.llt.ox), overridden by the key without the prefix, which is read instead (as maos does)
	open_config("powfs.dsa=[0]\npowfs.new=a\npowfs.dsa=1\npowfs.end=\npowfs0.llt.ox=[1 2]", 0);
	open_config("llt.ox=[3 4]", 0);
	readcfg_ignore("powfs0.llt.ox");
	w=readcfg_dmat(0, 0, "llt.ox");
	assert_int_equal(signal_caught, 0);//was "powfs0.llt.ox is already used"
	assert_int_equal(PN(w), 2);
	assert_float_equal(P(w, 0), 3, 0);
	dfree(w);
	readcfg_ignore("powfs.dsa");
	assert_int_equal(close_check(), 0);

	//values are parsed by the readers' parsers: factors, repeats, and commas mixed with spaces
	open_config("powfs.a=[1@2]\npowfs.b=2*[1 2]\npowfs.new=x\npowfs.c=[1 2,3]\npowfs.f=1/3\npowfs.end=\npowfs.new=y\npowfs.c=[0.5@2]*2\npowfs.f=-0.1\npowfs.end=", 0);
	dsa=NULL;
	assert_int_equal(readcfg_dblarr(&dsa, 2, 0, "powfs.a"), 2);//one entry per block, written with a repeat
	assert_float_equal(dsa[1], 1, 0);
	free(dsa); dsa=NULL;
	assert_int_equal(readcfg_dblarr(&dsa, 2, 0, "powfs.b"), 2);//one entry per block, with a factor
	assert_float_equal(dsa[1], 4, 0);
	free(dsa);
	w=readcfg_dmat(0, 0, "powfs.c");
	assert_int_equal(PN(w), 5);
	assert_float_equal(P(w, 2), 3, 0);
	assert_float_equal(P(w, 4), 1, 0);
	dfree(w);
	dsa=NULL;
	assert_int_equal(readcfg_dblarr(&dsa, 2, 0, "powfs.f"), 2);//written as 1/3 and -1/10: exact
	assert_true(dsa[0]==(real)(1./3));
	assert_true(dsa[1]==(real)-0.1);
	free(dsa);
	assert_int_equal(close_check(), 0);

	//errors: block not ended, end without block, += in a block or for a key of blocks
	open_config("powfs.new=a\npowfs.dsa=1", 0);
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	open_config("powfs.end=", 0);
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	open_config("powfs.new=b\npowfs.dsa+=[1]\npowfs.end=", 0);
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	open_config("powfs.dsa+=[1]", 0);
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	close_check();
}

/** Robustness: more values than requested and keys that are too long are errors. */
static void cfg_robust(void **state){
	(void)state;
	open_config("v=[1 2 3] s=[a,b,c]", 0);
	real *v=NULL;
	signal_caught=0;
	readcfg_dblarr(&v, 2, 0, "v");
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	char **str=NULL;
	readcfg_strarr(&str, 2, 0, "s");
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	char longkey[600];
	memset(longkey, 'a', sizeof(longkey)-1);
	longkey[sizeof(longkey)-1]=0;
	readcfg_peek("%s", longkey);
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	free(v); free_strarr(str, 2);
	close_check();
	//a circular or empty ref:, an empty key, and invalid names of values are errors, not crashes
	const char *bad[]={"a=ref:a", "a=ref:b b=ref:a", "a=ref:", ":a=1", "a: x= 1", "a: x=99999999999999"};
	for(unsigned int i=0; i<sizeof(bad)/sizeof(bad[0]); i++){
		signal_caught=0;
		open_config(bad[i], 0);
		if(readcfg_peek("a")) readcfg_peek_n("a");
		if(signal_caught!=SIGUSR2) fail_msg("{%s} did not call error()", bad[i]);
		close_check();
	}
}

/** Renamed and equivalent keys, removed keys, and references. */
static void cfg_rename(void **state){
	(void)state;
	//change records as in changes.conf
	open_config("old.key=>new.key alt.key==main.key gone.key==(removed)", -1);
	open_config("old.key=7 alt.key=[1 2] gone.key=3 other=ref:main.key", 0);
	assert_int_equal(readcfg_peek("gone.key"), 1);//the change record itself
	assert_int_equal(readcfg_int("new.key"), 7);
	assert_int_equal(readcfg_peek_n("main.key"), 2);
	//reference to another key
	dmat *o=readcfg_dmat(0, 0, "other");
	assert_int_equal(PN(o), 2);
	assert_float_equal(P(o, 1), 2, 0);
	dfree(o);
	dmat *mk=readcfg_dmat(0, 0, "main.key");
	assert_int_equal(PN(mk), 2);
	dfree(mk);
	//using a change record is an error
	signal_caught=0;
	readcfg_int("old.key");
	assert_int_equal(signal_caught, SIGUSR2);
	assert_int_equal(close_check(), 0);
	//a renamed key given an empty value
	open_config("old.key=>new.key", -1);
	open_config("old.key=", 0);
	assert_int_equal(readcfg_peek("new.key"), 1);
	assert_null(readcfg_str("new.key"));
	assert_int_equal(close_check(), 0);
}

/** Unknown, unused or multiply used entries are reported. */
static void cfg_errors(void **state){
	(void)state;
	//a key read but set nowhere: an error, or 0 with MAOS_PERMISSIVE=1
	open_config("a=1", 0);
	signal_caught=0;
	assert_int_equal(readcfg_int("missing.key"), 0);
	assert_int_equal(signal_caught, SIGUSR2);
	open_config("MAOS_PERMISSIVE=1", 0);
	signal_caught=0;
	assert_int_equal(readcfg_int("missing.key2"), 0);
	assert_float_equal(readcfg_dbl("missing.key3"), 0, 0);
	assert_int_equal(signal_caught, 0);
	open_config("MAOS_PERMISSIVE=", 0);//unset
	signal_caught=0;
	readcfg_dbl("missing.key4");
	assert_int_equal(signal_caught, SIGUSR2);
	readcfg_ignore("a");
	signal_caught=0;
	assert_int_equal(close_check(), 0);
	//unused entry with priority 0 (default) is only a warning
	open_config("unused.key=1", -1);
	assert_int_equal(close_check(), 0);
	//dbg. entries are never an error
	open_config("dbg.something=1", 0);
	assert_int_equal(close_check(), 0);
	//unused entry from the command line is an error
	open_config("unused.key=1", 0);
	assert_int_equal(close_check(), 1);
	//used twice
	open_config("a=1", 0);
	assert_int_equal(readcfg_int("a"), 1);
	signal_caught=0;
	readcfg_int("a");
	assert_int_equal(signal_caught, SIGUSR2);
	assert_int_equal(close_check(), 0);//already reported
	//invalid values
	open_config("i=1.5 d=abc", 0);
	signal_caught=0;
	readcfg_int("i");
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	readcfg_dbl("d");
	assert_int_equal(signal_caught, SIGUSR2);
	assert_int_equal(close_check(), 0);
	//invalid lines
	signal_caught=0;
	open_config("garbage", 0);
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	open_config("=5", 0);
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	//lines starting with __ are skipped
	open_config("__reset__", 0);
	assert_int_equal(signal_caught, 0);
	//missing file
	open_config("nonexistent_unittest.conf", -1);//silent
	assert_int_equal(signal_caught, 0);
	open_config("nonexistent_unittest.conf", 0);
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	assert_int_equal(close_check(), 0);
}

/** A file named by a key (as powfs.fnllt) is read where the key is set, with its level. */
static void cfg_prefix(void **state){
	(void)state;
	open_config("powfs.order=[4]", 3);
	open_config("powfs0.llt.extra=7", 4);//read after the key that names the file below: overrides it
	open_config_prefix("llt.order=8 llt.extra=2", "powfs0.", "powfs.order", 0);
	//string entries get one higher level than given. The entries are placed where the key was set.
	assert_int_equal(readcfg_peek_priority("powfs0.llt.order"), readcfg_peek_priority("powfs.order")+1);
	assert_int_equal(readcfg_peek_index("powfs0.llt.order"), readcfg_peek_index("powfs.order"));
	assert_int_equal(readcfg_int("powfs0.llt.order"), 8);
	assert_int_equal(readcfg_int("powfs0.llt.extra"), 7);
	lmat *order=readcfg_lmat(1, 0, "powfs.order");
	assert_int_equal(P(order, 0), 4);
	lfree(order);
	//the priority of the element that gives the file (powfs1.order) is used if it overrides the array
	open_config("powfs1.order=9", 5);
	open_config_prefix("llt.extra=3", "powfs1.", "powfs.order", 1);
	assert_int_equal(readcfg_peek_priority("powfs1.llt.extra"), 7);
	readcfg_ignore("powfs1.order");
	readcfg_ignore("powfs1.llt.extra");
	//a missing file with prefix is only a warning
	signal_caught=0;
	open_config_prefix("nonexistent_unittest.conf", "powfs1.", "powfs.order", 1);
	assert_int_equal(signal_caught, 0);
	assert_int_equal(close_check(), 0);

	//a key of the file set before the key that names it: an error at the same level
	open_config("powfs.order=[4 4 4 4]", 2);//level 3
	open_config("powfs2.llt.extra=1", 3);//level 4, as the string entries of the file below
	open_config("powfs2.order=9", 2);
	signal_caught=0;
	open_config_prefix("llt.extra=3", "powfs2.", "powfs.order", 2);
	assert_int_equal(signal_caught, SIGUSR2);
	//also the key without the prefix (for the only type that has it)
	open_config("llt.focus=1", 3);
	open_config("powfs3.order=9", 2);
	signal_caught=0;
	open_config_prefix("llt.focus=3", "powfs3.", "powfs.order", 3);
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	close_check();
	//at a lower level, it is replaced (with a warning): the file is named on the command line
	open_config("powfs.order=[4]", 2);
	open_config("powfs0.llt.extra=1", 0);//level 1
	open_config("powfs0.order=9", 2);//level 3
	signal_caught=0;
	open_config_prefix("llt.extra=3", "powfs0.", "powfs.order", 0);//level 4
	assert_int_equal(signal_caught, 0);
	assert_int_equal(readcfg_int("powfs0.llt.extra"), 3);
	readcfg_ignore("powfs.order");
	readcfg_ignore("powfs0.order");
	assert_int_equal(close_check(), 0);
	//the key that names the file given again with the same value does not move it
	open_config("powfs.order=[4]", 0);
	open_config("powfs0.order=9", 0);
	open_config("powfs0.llt.extra=1", 0);//after the key
	open_config("powfs0.order=9", 0);//the same value again
	signal_caught=0;
	open_config_prefix("llt.extra=3", "powfs0.", "powfs.order", 0);
	assert_int_equal(signal_caught, 0);
	assert_int_equal(readcfg_int("powfs0.llt.extra"), 1);
	readcfg_ignore("powfs.order");
	readcfg_ignore("powfs0.order");
	assert_int_equal(close_check(), 0);
	//old keys of the files loaded with a prefix are renamed
	open_config("powfs0_llt.d=0.5", 0);
	assert_float_equal(readcfg_dbl("powfs0.llt.d"), 0.5, 0);
	assert_int_equal(readcfg_peek_override("powfs0.llt.d", "powfs9.llt.d"), 1);
	assert_int_equal(readcfg_peek_override("powfs9.llt.d", "powfs0.llt.d"), 0);
	assert_int_equal(close_check(), 0);
}

/** Read existing .conf files (read only): include, path, changes.conf, and environment variables. */
static void cfg_files(void **state){
	(void)state;
	//the sub-folders of the configuration are searched, as maos does (setup_parms)
	addpath_subdirs(0, CONFDIR);
	//absolute file name with include= lines
	open_config(CONFDIR "/atm/atmr_single.conf", 0);
	dmat *ht=readcfg_dmat(0, 0, "atmr.ht");
	assert_int_equal(PN(ht), 1);
	assert_float_equal(P(ht, 0), 0, 0);
	dfree(ht);
	//the file has priority 0
	assert_int_equal(readcfg_peek_priority("atmr.wt"), 0);
	readcfg_ignore("atmr.wt");
	//files in the sub-folders are found by name, so include= works.
	//(A string that ends with .conf is treated as a file name.)
	//file entries can be overriden by the command line
	open_config("include=dm_single.conf dm.offset=[0.5]", -1);//level 0, as the main config file
	assert_int_equal(readcfg_peek_n("dm.ht"), 1);
	assert_int_equal(readcfg_peek_priority("dm.ht"), 0);
	dmat *off=readcfg_dmat(1, 0, "dm.offset");
	assert_float_equal(P(off, 0), 0.5, 0);
	dfree(off);
	readcfg_ignore("dm.ht");
	assert_int_equal(close_check(), 0);

	//path= adds a search directory. changes.conf is then found and loaded on the first call.
	open_config("path=" CONFDIR, 0);
	assert_int_equal(close_check(), 0);
	open_config("atm.zadeg=30", 0);//renamed to sim.zadeg in changes.conf
	assert_int_equal(readcfg_int("sim.zadeg"), 30);
	open_config("fov_sq34.conf", 0);//nested includes
	assert_int_equal(readcfg_peek_n("evl.thetax"), 9);
	assert_int_equal(readcfg_peek_priority("evl.thetax"), 0);
	dmat *wt=readcfg_dmat(9, 0, "evl.wt");
	assert_float_equal(dsum(wt), 1, 1e-12);
	dfree(wt);
	//MAOS_ entries set environment variables
	open_config("MAOS_UNITTEST_DUMMY=5", 0);
	LOG_LEVEL=-4;//read_sys_env() may reset it
	assert_non_null(getenv("MAOS_UNITTEST_DUMMY"));
	assert_string_equal(getenv("MAOS_UNITTEST_DUMMY"), "5");
	unsetenv("MAOS_UNITTEST_DUMMY");
	assert_int_equal(close_check(), 0);//entries from files have priority 0: unused entries are warnings

	//WFS types defined in blocks, including other type files (shttf includes shtt, which includes shngs)
	open_config("wfs_lgs_ttf_tt.conf", 0);
	assert_int_equal(readcfg_peek_nblock("powfs"), 3);
	assert_int_equal(readcfg_peek_n("powfs.lo"), 3);
	assert_int_equal(readcfg_peek_n("wfs.thetax"), 9);
	real *dsa=NULL;
	assert_int_equal(readcfg_dblarr(&dsa, 3, 0, "powfs.dsa"), 3);
	assert_float_equal(dsa[0], 0, 0);
	assert_float_equal(dsa[1], -2, 0);
	assert_float_equal(dsa[2], -1, 0);
	free(dsa);
	dmat *wvl=readcfg_dmat(0, 0, "powfs.wvl");
	assert_int_equal(PN(wvl), 7);
	dfree(wvl);
	//powfs_none.conf on the command line removes them
	open_config("powfs_none.conf", 1);
	assert_int_equal(readcfg_peek_nblock("powfs"), 0);
	assert_int_equal(readcfg_peek_n("powfs.type"), 0);
	assert_int_equal(readcfg_peek_n("wfs.thetax"), 0);
	assert_int_equal(close_check(), 0);
	freepath();
}

/** Names of values given by "key: name=value ..." in enums.conf are replaced by the values when read, ignoring case. */
static void cfg_enum(void **state){
	(void)state;
	open_config(CONFDIR "/enums.conf", -1);
	open_config("powfs.type=[sh PY sh] tomo.alg=Auto tomo.precond=ref:tomo.alg atm.interp=[step 2*pchip inf 1e1] recon.alg=lsr", 0);
	open_config("powfs2.type=py", 0);//element override
	int *type=NULL;
	assert_int_equal(readcfg_intarr(&type, 3, 0, "powfs.type"), 3);
	assert_int_equal(type[0], 0);
	assert_int_equal(type[1], 1);
	assert_int_equal(type[2], 1);
	free(type);
	assert_int_equal(readcfg_int("tomo.alg"), -1);
	assert_int_equal(readcfg_int("tomo.precond"), -1);//names of the referenced key
	dmat *x=readcfg_dmat(0, 0, "atm.interp");
	assert_int_equal(PN(x), 4);
	assert_float_equal(P(x, 0), 0, 0);
	assert_float_equal(P(x, 1), 6, 0);
	assert_true(isinf(P(x, 2)));
	assert_float_equal(P(x, 3), 10, 0);
	dfree(x);
	assert_int_equal(readcfg_int("recon.alg"), 1);
	//a name that is not given for the key
	signal_caught=0;
	open_config("recon.split=cgx", 0);
	readcfg_int("recon.split");
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	assert_int_equal(close_check(), 0);
}

/*Clear the configuration even if a test fails.*/
static int teardown(void **state){
	(void)state;
	close_config("%s", "");
	signal_caught=0;
	return 0;
}
#define TEST(f) cmocka_unit_test_teardown(f, teardown)
/** A file with include=once may be included only once; include=once must be its first entry. */
static void cfg_once(void **state){
	(void)state;
	open_config(CONFDIR "/dbg.conf", 0);
	open_config("dbg.atm_method=7", 1);
	signal_caught=0;
	open_config(CONFDIR "/dbg.conf", 1);//again: skipped with a warning, so it does not reset dbg.atm_method
	assert_int_equal(signal_caught, 0);
	assert_int_equal(readcfg_int("dbg.atm_method"), 7);
	close_config("%s", "");
	open_config(CONFDIR "/dbg.conf", 0);//after close_config(), it is a new configuration
	assert_int_equal(readcfg_int("dbg.atm_method"), 0);
	open_config("a=1\ninclude=once", 0);//not in a file
	assert_int_equal(signal_caught, SIGUSR2);
	signal_caught=0;
	close_config("%s", "");
	signal_caught=0;
	//a complete .conf first on the command line replaces the default one
	const char *rest=NULL;
	char *fn=readcfg_cmd_main(CONFDIR "/dbg.conf\nsim.end=1", &rest);
	assert_non_null(fn);
	assert_string_equal(rest, "sim.end=1");
	free(fn);
	assert_null(readcfg_cmd_main("sim.end=1\n" CONFDIR "/dbg.conf", &rest));//not first
	assert_null(readcfg_cmd_main(CONFDIR "/changes.conf", &rest));//no include=once
}

UNITTEST_MAIN(
	TEST(cfg_basic),
	TEST(cfg_relax),
	TEST(cfg_priority),
	TEST(cfg_comment),
	TEST(cfg_unused),
	TEST(cfg_append),
	TEST(cfg_elem),
	TEST(cfg_block),
	TEST(cfg_robust),
	TEST(cfg_rename),
	TEST(cfg_errors),
	TEST(cfg_prefix),
	TEST(cfg_files),
	TEST(cfg_enum),
	TEST(cfg_once)
)
