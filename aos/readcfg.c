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
  read the config file, parse the tokens and store into a binary tree.
  then user can query tokens using read_int, read_real, or read_array
*/

#include <search.h>
#include <ctype.h>
#include <limits.h>
#include <fnmatch.h>
#include <strings.h> //strncasecmp
#include "readcfg.h"
/**
   Routines to read .conf type config files. Each entry is composed of a key and
   a value. The entries are maintained in a tree. Each entry can be
   retrieved from the key.
*/
/**
   Compatibility mode: old keys are automatically renamed to new keys.
*/
/**
   Whether MAOS_PERMISSIVE is set: read when checked, so that it may also be
   given in a .conf file or on the command line.
*/
static int permissive(void){
	const char *val=getenv("MAOS_PERMISSIVE");
	return val&&atoi(val)>0;
}

static void* MROOT=NULL;
static void* MERGED=NULL;//the arrays of groups as read (see merged_add()), saved by close_config().
static void* MENUM=NULL;//the names of the values of keys (see enum_add()).
static char **file_keys=NULL;//the keys that give files loaded with a prefix (see open_config_prefix()).
static int nfile_key=0;
static char* default_config=NULL;
typedef struct STORE_T{
	char* key;    //Name of the entry
	char* data;   //Value of the entry
	int index;	  //Position in the reading order: of two records, the one read later prevails (see store_newer()).
	int vindex;   //Position where the value was set: index moves when the same value is given again, vindex does not.
	int priority;//Level of the entry: 0 for the main config file, positive for the command line (set by the user), -1 for a replacement entry.
	int flag;    //-1: a replacement entry. 0: not used. 1: used once. Others: error happens.
	int prefix;  //whether this is prefix'ed entry.
	int block;   //1: set in a block (see group_t).
	int dflt;    //1: a default of a group at its reset, replaced (not appended to) by +=.
	int renamed; //1: a replacement entry (old=>new) that warns when the old key is used.
	int merged;  //1: assembled into an array of a group when read (see getrecord_block()), which is saved instead. 2: the array (see merged_add()).
}STORE_T;
/**
   Compare two STORE_T by key for the binary tree.

   @param[in] a The first STORE_T.
   @param[in] b The second STORE_T.
   @return Negative, zero, or positive as strcmp() of the keys.
*/
static int key_cmp(const void* a, const void* b){
	return strcmp(((STORE_T*)a)->key, ((STORE_T*)b)->key);
}

/*Keep record of all the strings so that we can check whether they have all been used. */
/**number of total records*/
static long nstore=0;
/**number of read records*/
static long nused=0;
static int nbad=0;//number of records that are not recognized or used more than once, which are errors (see print_key()).
/**whether changes.conf has been loaded.*/
static int changes_loaded=0;
/**
   A group of arrays with one element per block, e.g., the WFS types, whose
   powfs.* arrays have one element per type. A block starts with powfs.new=name
   and ends with powfs.end (in the same file). In block i, powfs.key=value is
   stored as powfs<i>.key and any other key, e.g., wfs.key, as powfs<i>.wfs.key.
   Arrays are assembled from the blocks when read (see getrecord_block()).
*/
typedef struct group_t{
	char name[32];//the group, e.g., powfs
	int n;        //number of blocks
	char **names; //name of each block
	int reset;    //group.reset has been used
	int appended; //+= has been used for a key of the group (since group.reset): blocks cannot be used.
	int arrays;   //a key of the group is set with = after group.reset and before any block: the arrays give the elements.
	int user;     //a block is defined or the group is reset with priority>0, i.e., not by the main config file.
}group_t;
#define NGROUP_MAX 8
static group_t groups[NGROUP_MAX];
static int ngroup=0;
static int blk_group=-1;//group of the open block. -1: none
static int blk_depth=0; //depth of the file that opened the block
static int blk_nested=0;//blocks opened by files included in the open block (ignored)
static int cfg_depth=0; //depth of the file being read
#define CFG_MAXDEPTH 64
static char *cfg_files[CFG_MAXDEPTH];//the files being read, by depth (1 based); NULL for an input string
static char **once_files=NULL;//files read that have include=once
static char **once_by=NULL;//the file that included each of them first
static int nonce=0;
static int key_old_prefix(const char *var, char *out, size_t nout);
static int group_find(const char *name, size_t len, int add);
#define STRICT 1

/**
   trim the spaces before and after string. str is modified to skip leading spaces.

   @param[in,out] str The string, modified in place. Set to NULL if the result is empty.
*/
static void strtrim(char** str){
	if(!*str) return;
	long iend;
	/*turn non-printable characters, coma, and semicolumn, to space */
	for(char* tmp=*str; !is_end(*tmp); tmp++){
		if(!isgraph((unsigned char)*tmp)||isspace((unsigned char)*tmp)){
			*tmp=' ';
		}
	}
	/*remove leading spaces. */
	while(!is_end(**str)&&isspace((unsigned char)(*str)[0])) (*str)++;
	iend=(long)strlen(*str)-1;
	/*remove tailing spaces. */
	while(iend>=0&&(isspace((unsigned char)(*str)[iend])||(*str)[iend]==';')){
		(*str)[iend]='\0';
		iend--;
	}
	/*remove continuous spaces */
	char* tmp2=*str;
	int issp=0;
	for(char* tmp=*str; !is_end(*tmp); tmp++){
		if(*tmp=='['){
			issp=2; //skip space after [
		} else if(*tmp==' '){
			if(issp){//skip multiple space
				continue;
			} else{
				issp=1;
			}
		} else if(*tmp==']'){
			if(issp==1){//remove space before ]
				tmp2--;
			} else{
				issp=2;//skip space after ]
			}
		} else{
			issp=0;
		}
		/*copy the string. */
		*tmp2=*tmp;
		tmp2++;
	}
	*tmp2='\0';/*properly end the string */
	if(is_end(**str)) *str=NULL;
}
/**
   remove "" or '' around a string from config file. Accept whole string if
   quotes are not found.

   @param[in] data The input string.
   @return Newly allocated string; the caller frees it.
*/
static char* strextract(const char* data){
	const char *start=data, *end=0;
	start=trim_string(data, &end);
	return mystrndup(start, end-start);
}
/**
   Remove comment (after #), leading spaces, and trailing line break and spaces from a
   string.

   @param[in,out] line The string, modified in place.
   @return Pointer into line after leading spaces, or NULL if line is NULL or empty.
*/
static char* squeeze(char* line){
	char* sline, * comment;
	if(!line){
		sline=NULL;
	} else{
	/*Remove comment*/
		comment=strchr(line, '#');
		if(comment){
			comment[0]='\0';
		}
		/*Remove trailing linebreak, semi-colon, and spaces*/
		long nread=(long)strlen(line)-1;
		while(nread>=0&&(isspace((unsigned char)line[nread])||is_end(line[nread]))){
			line[nread]='\0';
			nread--;
		}
		/*Remove leading spaces*/
		sline=line;
		while(isspace((unsigned char)sline[0])) sline++;
		if(is_end(sline[0]))  sline=NULL;
	}
	return sline;
}
static FILE* fpout=NULL;
static const STORE_T **save_list=NULL;//the records to save, collected by print_key() and print_merged().
static long save_n=0;
/**
   Add a record to save_list.

   @param[in] store The record.
*/
static void save_add(const STORE_T *store){
	save_list=myrealloc(save_list, save_n+1, const STORE_T *);
	save_list[save_n++]=store;
}
/**
   Compare two records in save_list by key for qsort().
*/
static int save_cmp(const void *a, const void *b){
	return strcmp((*(const STORE_T *const *)a)->key, (*(const STORE_T *const *)b)->key);
}
/**
   Whether a key gives files loaded with a prefix (see open_config_prefix()):
   the array, e.g., powfs.fnllt, or one of its elements, e.g., powfs1.fnllt.

   @param[in] key The key.
   @return 1 if so, 0 otherwise.
*/
static int key_is_file(const char *key){
	for(int i=0; i<nfile_key; i++){
		const char *dot=strchr(file_keys[i], '.');
		const size_t len=dot-file_keys[i];
		if(!strncmp(key, file_keys[i], len)){
			const char *rest=key+len;
			while(isdigit((unsigned char)*rest)) rest++;
			if(!strcmp(rest, dot)) return 1;
		}
	}
	return 0;
}
/**
   Save the records of save_list to fpout in the order of the keys, and empty
   the list. A record with a priority higher than that of the main config file,
   i.e., which overrides it, is marked by the comment ##override. A key that
   gives files loaded with a prefix is commented out after an empty value, as
   the files are saved by their entries, which override them if the line is
   uncommented, as for the main config file.
*/
static void save_records(void){
	qsort(save_list, save_n, sizeof(const STORE_T *), save_cmp);
	for(long i=0; i<save_n; i++){
		const STORE_T *store=save_list[i];
		const char *data=(store->data&&strcmp(store->data, "ignore"))?store->data:"";
		if(key_is_file(store->key)){//no file, unless the following line is uncommented
			fprintf(fpout, "%s=[]\n#", store->key);
		}
		fprintf(fpout, "%s=%s%s\n", store->key, data, store->priority>0?" ##override":"");
	}
	free(save_list); save_list=NULL; save_n=0;
}
/**
   Levenshtein edit distance of two strings: the number of characters to insert,
   delete, or replace to turn one into the other.

   @param[in] a The first string.
   @param[in] b The second string.
   @return The distance.
*/
static size_t edit_distance(const char *a, const char *b){
	const size_t nb=strlen(b);
	size_t *row=mycalloc(nb+1, size_t);
	for(size_t j=0; j<=nb; j++) row[j]=j;
	for(size_t i=1; a[i-1]; i++){
		size_t diag=row[0];//row[i-1][j-1]
		row[0]=i;
		for(size_t j=1; j<=nb; j++){
			const size_t up=row[j];//row[i-1][j]
			size_t d=diag+(a[i-1]!=b[j-1]);
			if(up+1<d) d=up+1;
			if(row[j-1]+1<d) d=row[j-1]+1;
			row[j]=d;
			diag=up;
		}
	}
	const size_t ans=row[nb];
	free(row);
	return ans;
}
static const char *suggest_key=NULL;//the unrecognized key of suggest().
static const char *suggest_best=NULL;//the closest used key found.
static size_t suggest_dist=0;//its edit distance.
/**
   twalk() callback of suggest() that finds the used record closest to suggest_key.
*/
static void suggest_walk(const void *key, VISIT which, int level){
	(void)level;
	if(which==leaf||which==postorder){
		const STORE_T *store=*((const STORE_T **)key);
		if(store->flag>0){
			const size_t d=edit_distance(suggest_key, store->key);
			if(d<suggest_dist){
				suggest_dist=d;
				suggest_best=store->key;
			}
		}
	}
}
/**
   Suggest a key that is used for one that is not recognized, likely misspelled.

   @param[out] buf Buffer for the suggestion, e.g., " Did you mean sim.dt?", or empty if none.
   @param[in] nbuf Size of buf.
   @param[in] key The unrecognized key.
*/
static void suggest(char *buf, size_t nbuf, const char *key){
	size_t maxdist=strlen(key)/3;//at most a third of the characters differ
	if(maxdist>3) maxdist=3;
	suggest_key=key;
	suggest_best=NULL;
	suggest_dist=maxdist+1;
	if(maxdist) twalk(MROOT, suggest_walk);
	if(suggest_best){
		snprintf(buf, nbuf, " Did you mean %s?", suggest_best);
	}else{
		buf[0]=0;
	}
	suggest_key=suggest_best=NULL;
}
/**
   twalk() callback that collects each record to save (see save_records()) and
   checks for unused or multiply used records. The records assembled into an
   array of a group are saved as the array instead (see print_merged()).

   @param[in] key Pointer to the STORE_T pointer of the node.
   @param[in] which The node visit order.
   @param[in] level Unused.
*/
static void print_key(const void* key, VISIT which, int level){
	const STORE_T* store=*((const STORE_T**)key);
	(void)level;
	if((which==leaf||which==postorder) && store->flag!=-1){
		if(fpout&&!store->merged){
			save_add(store);
		}
		if(store->flag!=1&&(!store->data||strcmp(store->data, "ignore"))){
			if(store->flag==0){
				char hint[600];
				suggest(hint, sizeof(hint), store->key);
				if(!store->priority||permissive()||!strncmp(store->key, "dbg.", 4)){
					warning("%s is not recognized, value is %s.%s\n", store->key, store->data, hint);
				} else{//reported together after all are listed (see close_config())
					logerr(-4, RED, "Error: %s is not recognized, value is %s.%s\n", store->key, store->data, hint);
					nbad++;
				}
			} else if(store->flag>1){
				if(permissive()){
					warning("%s is used %d times\n", store->key, store->flag);
				} else{
					logerr(-4, RED, "Error: %s is used %d times.\n", store->key, store->flag);
					nbad++;
				}
			}
		}
	}
}
/**
   twalk() callback that collects the arrays of groups as read (see merged_add()) to save (see save_records()).

   @param[in] key Pointer to the STORE_T pointer of the node.
   @param[in] which The node visit order.
   @param[in] level Unused.
*/
static void print_merged(const void *key, VISIT which, int level){
	(void)level;
	if(which==leaf||which==postorder){
		save_add(*((const STORE_T **)key));
	}
}
static void **delete_root=NULL;//the tree of delete_leaf()
/**
   twalk() callback that deletes and frees leaf records of the tree delete_root.

   @param[in] key Pointer to the STORE_T pointer of the node.
   @param[in] which The node visit order.
   @param[in] level Unused.
*/
static void delete_leaf(const void* key, VISIT which, int level){
	(void)level;
	if(which==leaf){
		STORE_T* store=*((STORE_T**)key);
		tdelete(store, delete_root, key_cmp);
		free(store->key);
		free(store->data);
		free(store);
	}
}
/**
   Delete all configuration records and reset the readcfg state.
*/
void erase_config(){
	delete_root=&MROOT;
	while(MROOT){
		twalk(MROOT, delete_leaf);
	}
	delete_root=&MERGED;
	while(MERGED){
		twalk(MERGED, delete_leaf);
	}
	delete_root=&MENUM;
	while(MENUM){
		twalk(MENUM, delete_leaf);
	}
	delete_root=NULL;
	free_strarr(file_keys, nfile_key);
	file_keys=NULL;
	nfile_key=0;
	nused=0;
	nstore=0;
	changes_loaded=0;
	free(default_config); default_config=NULL;
	for(int ig=0; ig<ngroup; ig++){
		free_strarr(groups[ig].names, groups[ig].n);
	}
	memset(groups, 0, sizeof(groups));
	ngroup=0;
	blk_group=-1;
	blk_nested=0;
	cfg_depth=0;
	free_strarr(once_files, nonce); once_files=NULL;
	free_strarr(once_by, nonce); once_by=NULL;
	nonce=0;
}
/**
   Whether record a overrides record b: read later. The level (priority) does
   not matter: the main config file is read before the command line.
*/
static int store_newer(const STORE_T *a, const STORE_T *b){
	return a->index>b->index;
}
/**
   Find a group by name.

   @param[in] name The name, not necessarily terminated.
   @param[in] len Length of the name.
   @param[in] add Whether to add the group if it does not exist.
   @return Index of the group, or -1 if not found.
*/
static int group_find(const char *name, size_t len, int add){
	for(int ig=0; ig<ngroup; ig++){
		if(strlen(groups[ig].name)==len&&!strncmp(groups[ig].name, name, len)) return ig;
	}
	if(!add) return -1;
	if(ngroup==NGROUP_MAX||len>=sizeof(groups[0].name)){
		error("Too many groups of blocks or the name %.*s is too long.\n", (int)len, name);
		return -1;
	}
	memcpy(groups[ngroup].name, name, len);
	groups[ngroup].name[len]=0;
	return ngroup++;
}
static STORE_T **reset_list=NULL;//records to delete, collected by collect_block().
static long reset_n=0;
static const char *reset_name=NULL;
/**
   twalk() callback that collects records set in the blocks of group reset_name.
*/
static void collect_block(const void *key, VISIT which, int level){
	(void)level;
	if(which==leaf||which==postorder){
		STORE_T *store=*((STORE_T **)key);
		size_t len=strlen(reset_name);
		if(strncmp(store->key, reset_name, len)) return;
		if(store->block&&isdigit((unsigned char)store->key[len])){
			reset_list=myrealloc(reset_list, reset_n+1, STORE_T *);
			reset_list[reset_n++]=store;
		}else if(store->key[len]=='.'&&store->flag!=-1){
			store->dflt=1;
		}
	}
}
/**
   Remove all blocks of a group (powfs.reset), so the following blocks start
   again from index 0. Entries such as powfs1.dsa given directly are kept. The
   arrays of the group, e.g., powfs.dsa, become defaults: the first += (in
   files that define a type by appending to each array) replaces them.

   @param[in] ig Index of the group.
*/
static void group_reset(int ig){
	reset_name=groups[ig].name;
	reset_n=0;
	if(MROOT) twalk(MROOT, collect_block);
	for(long i=0; i<reset_n; i++){
		STORE_T *store=reset_list[i];
		tdelete(store, &MROOT, key_cmp);
		if(store->flag==1) nused--;
		nstore--;
		free(store->key);
		free(store->data);
		free(store);
	}
	free(reset_list); reset_list=NULL; reset_n=0; reset_name=NULL;
	free_strarr(groups[ig].names, groups[ig].n);
	groups[ig].names=NULL;
	groups[ig].n=0;
	groups[ig].reset=1;
	groups[ig].appended=0;
	groups[ig].arrays=0;
}
/**
   Handle the lines that start, end, or reset a block: group.new=name,
   group.end, and group.reset. The latter two may also have an empty value
   (group.end=), which is needed on the command line, where entries are
   separated at =.

   @param[in] var The key (or the whole line if there is no =).
   @param[in] value The value.
   @param[in] eql Whether the line has =.
   @param[in] priority The priority of the line: group_t.user is set if positive.
   @return 1 if the line is handled, 0 otherwise.
*/
static int block_marker(const char *var, const char *value, int eql, int priority){
	const char *dot=var?strchr(var, '.'):NULL;
	if(!dot||dot==var||strchr(dot+1, '.')) return 0;
	const char *what=dot+1;
	const size_t len=dot-var;
	if(eql&&!strcmp(what, "new")){
		if(blk_group!=-1){
			if(group_find(var, len, 0)==blk_group&&cfg_depth>blk_depth){
				blk_nested++;//a file included in the open block: use only its values
			}else{
				error("%s=%s: block %s of %s is not ended with %s.end.\n", var, value?value:"",
					groups[blk_group].names[groups[blk_group].n-1], groups[blk_group].name, groups[blk_group].name);
			}
			return 1;
		}
		int ig=group_find(var, len, 1);
		if(ig<0) return 1;
		group_t *grp=&groups[ig];
		if(grp->appended){
			error("%s=%s: cannot be used after += for keys of %s (since %s.reset).\n", var, value?value:"", grp->name, grp->name);
		}
		grp->names=myrealloc(grp->names, grp->n+1, char *);
		grp->names[grp->n]=value?strextract(value):strdup("");
		grp->n++;
		if(priority>0) grp->user=1;
		blk_group=ig;
		blk_depth=cfg_depth;
		blk_nested=0;
		return 1;
	}
	//no value: group.end, or group.end= (on the command line) for a group with blocks (sim.end= is a key)
	const int bare=!eql||((!value||!value[0])&&group_find(var, len, 0)!=-1);
	if(bare&&!strcmp(what, "end")){
		if(blk_group!=-1&&group_find(var, len, 0)==blk_group){
			if(blk_nested>0&&cfg_depth>blk_depth){
				blk_nested--;
				return 1;
			}else if(cfg_depth==blk_depth){
				blk_group=-1;
				return 1;
			}
		}
		error("%s: there is no block of %.*s started in this file.\n", var, (int)len, var);
		return 1;
	}else if(bare&&!strcmp(what, "reset")){
		if(blk_group!=-1){
			error("%s: block %s of %s is not ended.\n", var, groups[blk_group].names[groups[blk_group].n-1], groups[blk_group].name);
		}else{
			int ig=group_find(var, len, 0);
			if(ig<0) ig=group_find(var, len, 1);
			if(ig>=0){
				group_reset(ig);
				if(priority>0) groups[ig].user=1;
			}
		}
		return 1;
	}
	return 0;
}
/**
   Save all configs to file and check for unused config options. The file has
   all the records, so that it reproduces the simulation by itself, after the
   inclusion of the main config file commented out; those that override the
   main config file are marked by ##override. The arrays of a group with blocks
   (e.g., powfs.dsa) are saved as read, with one element for each block,
   instead of the records of the blocks. A group whose blocks are defined or
   which is reset by other input is reset first, for use with the main config
   file included.

   @param[in] format The printf style format of the output file name, followed by its arguments. NULL to skip saving.
*/
void close_config(const char* format, ...){
	format2fn;
	const char* fnout=format?fn:NULL;
	if(MROOT){
		dbg("Used %ld of %ld supplied keys\n", nused, nstore);
		if(fnout&&strlen(fnout)>0&&!disable_save) fpout=fopen(fnout, "w");
		if(fpout){
			fprintf(fpout, "include=once #a complete configuration: may be given first on the command line without -c\n");
			if(default_config) fprintf(fpout, "#include=%s\n", default_config);
			for(int ig=0; ig<ngroup; ig++){//the blocks are saved as arrays (see print_merged()), which follow the reset
				if(groups[ig].user) fprintf(fpout, "%s.reset\n", groups[ig].name);
			}
		}
		nbad=0;
		twalk(MROOT, print_key);
		if(fpout){
			if(MERGED) twalk(MERGED, print_merged);
			save_records();
		}
		if(fpout){ fclose(fpout); fpout=NULL; }
	}
	const int nbad2=nbad;
	nbad=0;
	erase_config();
	if(nbad2){
		error("%d config %s not recognized or used more than once (listed above). Set env MAOS_PERMISSIVE=1 to ignore the error.\n",
			nbad2, nbad2>1?"entries are":"entry is");
	}
}

/**
   Whether s starts with a name (a letter or _ followed by letters, digits, or
   _) of length len.
*/
static int enum_isname(const char *s, size_t len){
	if(!len||!(isalpha((unsigned char)s[0])||s[0]=='_')) return 0;
	for(size_t i=1; i<len; i++){
		if(!(isalnum((unsigned char)s[i])||s[i]=='_')) return 0;
	}
	return 1;
}
/**
   Give names to the values of a key, from a line "key: name=value ..." (see
   enums.conf, written by scripts/enums2conf.py from the enums of the code). A
   name is then replaced by its value when the key is read (see enum_apply()).
   The names of powfs.key also apply to powfs<i>.key. A later line for the same
   key replaces the names.

   @param[in] key The key.
   @param[in] names The names and their integer values.
*/
static void enum_add(const char *key, const char *names){
	char *table=(char *)calloc(strlen(names)+1, 1);//the values written as %d are not longer than in names
	size_t n=0;
	const char *p=names;
	while(1){
		while(isspace((unsigned char)p[0])||p[0]==',') p++;
		if(!p[0]) break;
		const char *eq=strchr(p, '=');
		char *end=NULL;
		long val=0;
		if(eq&&!isspace((unsigned char)eq[1])) val=strtol(eq+1, &end, 10);
		if(!eq||!end||!enum_isname(p, eq-p)||end==eq+1||!(is_end(end[0])||isspace((unsigned char)end[0])||end[0]==',')
			||val<INT_MIN||val>INT_MAX){
			error("%s: %s: entries must be name=integer (int).\n", key, names);
			free(table);
			return;
		}
		if(n) table[n++]=' ';
		memcpy(table+n, p, eq+1-p);//name=
		n+=eq+1-p;
		n+=snprintf(table+n, end-eq, "%d", (int)val);//enum_apply() assumes at most 11 characters
		p=end;
	}
	STORE_T *store=mycalloc(1, STORE_T);
	store->key=strdup(key);
	store->data=table;
	void *found=tfind(store, &MENUM, key_cmp);
	if(found){
		STORE_T *old=*(STORE_T **)found;
		free(old->data); old->data=store->data;
		free(store->key); free(store);
	}else if(!tsearch(store, &MENUM, key_cmp)){
		error("Error inserting to tree\n");
	}
}
/**
   Find the names of the values of a key (see enum_add()).

   @param[in] key The key. For powfs<i>.key, those of powfs.key are used.
   @return The names as name=value separated by space, or NULL if the key has none.
*/
static const char *enum_table(const char *key){
	if(!MENUM) return NULL;
	char key2[512];
	const char *p=key;
	while(isalpha((unsigned char)p[0])) p++;
	const char *q=p;
	while(isdigit((unsigned char)q[0])) q++;
	if(q>p&&q[0]=='.'){
		snprintf(key2, sizeof(key2), "%.*s%s", (int)(p-key), key, q);
	}else{
		strscpy(key2, key, sizeof(key2));
	}
	STORE_T tmp;
	tmp.key=key2;
	void *found=tfind(&tmp, &MENUM, key_cmp);
	return found?(*(STORE_T **)found)->data:NULL;
}
/**
   Replace the names in the value of a record by their values (see enum_add()),
   which is done when it is read. Names are matched ignoring case. A name that
   is not given for the key is an error, except inf and nan.

   @param[in,out] store The record.
*/
static void enum_apply(STORE_T *store){
	if(!store||!store->data||!mystrcmp(store->data, "ref:")) return;
	const char *data=store->data;
	const char *p=data;
	while(p[0]&&!isalpha((unsigned char)p[0])&&p[0]!='_') p++;
	if(!p[0]) return;//no names
	const char *table=enum_table(store->key);
	if(!table) return;
	char *out=(char *)malloc(strlen(data)*12+1);//a name has at least one character, and a value of int at most 11.
	size_t n=0;
	for(size_t i=0; data[i];){
		const char c=data[i];
		if((isalpha((unsigned char)c)||c=='_')&&!(i>0&&(isalnum((unsigned char)data[i-1])||data[i-1]=='_'||data[i-1]=='.'))){
			size_t len=1;
			while(isalnum((unsigned char)data[i+len])||data[i+len]=='_') len++;
			const char *val=NULL;
			size_t nval=0;
			if(len==3&&(!strncasecmp(data+i, "inf", 3)||!strncasecmp(data+i, "nan", 3))){
				val=data+i; nval=3;
			}else{
				for(const char *t=table; t[0]&&!val;){
					const char *eq=strchr(t, '=');
					const char *end=strchr(eq, ' ');
					if(!end) end=eq+strlen(eq);
					if((size_t)(eq-t)==len&&!strncasecmp(t, data+i, len)){
						val=eq+1; nval=end-val;
					}
					t=end[0]?end+1:end;
				}
			}
			if(!val){
				error("%s=%s: %.*s is not a valid name. Use one of %s, or a number.\n", store->key, data, (int)len, data+i, table);
				free(out);
				return;
			}
			memcpy(out+n, val, nval);
			n+=nval;
			i+=len;
		}else{
			out[n++]=c;
			i++;
		}
	}
	out[n]='\0';
	free(store->data);
	store->data=out;
}
/**
   An entry of a file named by a key (prefixed, e.g., powfs0.llt.focus from
   llt_CL.conf of powfs0.fnllt) replaces old, which is set before that key: the
   file is read at the place of the key. An error if old has the same level
   (set it after the key instead), a warning if old is at a lower level (the
   file is named on the command line) and has another value.

   @param[in] old The record set before the key that names the file.
   @param[in] store The entry of the file.
   @param[in] file The file.
*/
static void prefix_before(const STORE_T *old, const STORE_T *store, const char *file){
	if(old->priority>=store->priority){
		error("%s is set before the key that names the file of %s (here %s), which is read at the place of that key and would replace it. Set %s after that key.\n",
			old->key, store->key, file, old->key);
	}else if(((old->data==NULL)!=(store->data==NULL))||(old->data&&store->data&&strcmp(old->data, store->data))){
		warning("%s=%s is replaced by %s=%s (from %s) of the file named later on the command line.\n",
			old->key, old->data?old->data:"", store->key, store->data?store->data:"", file);
	}
}
/**
   Start the read config process by opening .conf files and fill the entries in
   a hash table. The entry read last wins (index, the reading position). The
   priority is the level of the entry, used only for the checks: 0 for the main
   configuration file, positive for the command line (set by the user); -1
   marks replacement entries.

   @param[in] config_in The .conf file to read, or a string of key=value entries.
   @param[in] prefix If not NULL, prefix the key with this.
   @param[in] priority Level of the entries (one more for a string of key=value entries).
   @param[in] index Only when prefix is set: the position of the entries, that of the key naming the file (-1: before all others, see open_config_base()).
   @param[in] level Embedding level.
*/
static void open_config_full(const char* config_in, const char* prefix, int priority, const int index, const unsigned int level){
	if(!config_in) return;
	if(!changes_loaded){//on first call, load changes.conf
		changes_loaded=1;
		open_config_full("changes.conf", NULL, -1, 0, 0);
		open_config_full("enums.conf", NULL, -1, 0, 0);
	}
	FILE* fd=NULL;
	char* config_file=NULL;
	char* config_dir=NULL;//directory for config_file
	static int current_index=0;
	if(check_suffix(config_in, ".conf")){
		config_file=search_file(config_in, 0);
		if(!config_file||!(fd=fopen(config_file, "r"))){
			if(priority<0){
				dbg("Cannot open file %s for reading.\n", config_in);
			}else if(!prefix){
				error("Cannot open file %s for reading.\n", config_in);
			}else{
				warning("Cannot open file %s for reading. Ignored (prefix=%s)\n", config_in, prefix);
			}
			return;
		}
		config_dir=mydirname(config_file);
		if(priority==0 && !default_config){//used in close_config to reproduce the simulation
			default_config=strdup(config_file);//use full path to avoid recursive inclusion when maos_recent.conf is used as the initial file.
			//dbg("set default_config=%s\n", default_config);
			addpath2(-1, "%s", config_dir);
			//if(priority==1) priority=0;//default config has priority=0
		}
	} else{
		priority++;//direct entries are one level higher
		while(isspace((unsigned char)config_in[0])){
			config_in++;//skip leading space.
		}
		if(config_in[0]=='/'&&config_in[1]=='/'){//skip leading //, but keep / of an absolute file name.
			while(config_in[0]=='/') config_in++;
		}
		if(config_in[0]==0) return;
		config_file=strdup(config_in);
		parse_argopt(config_file, NULL);
		char* end;
		//Remove trailing space
		for(end=config_file+strlen(config_file)-1; end>=config_file; end--){
			if(isspace((unsigned char)*end)||*end=='\n') *end='\0';
			else break;
		}
		if(end<config_file){
			dbg("config %s is empty\n", config_in);
			free(config_file);
			return;
		}
	}
	if(prefix){
		info("%s loaded with prefix %s\n", config_file, prefix);
	}else if(!strcmp(config_in, "changes.conf")||!strcmp(config_in, "enums.conf")){
		dbg("Loaded %s\n", config_in);
	}else{
		info_once("Loaded configurations:\n");
		if(level<5 && fd){
			char indent[20]={0}; 
			if(level>1){
				memset(indent, ' ', (level-1)*4);
			}
			if(level>0){
				indent[(level-1)*4]='|';
				indent[(level-1)*4+1]='_';
				indent[(level-1)*4+2]='_';
				indent[(level-1)*4+3]='_';
			}
			info("%s%s\n", indent, config_file);
		}
	}
	char* sline=NULL;
	int countnew=0;
	int countold=0;
	//int countskip=0;
#define MAXLN 10000
	char ssline[MAXLN];
	ssline[0]='\0';/*stores the available line. */
	char line[MAXLN];//line concatenates to ssline if ends with /
	char* config_line=config_file;//contains config lines
	const int depth=++cfg_depth;
	if(depth<CFG_MAXDEPTH){
		cfg_files[depth]=fd?config_file:NULL;
		for(int id=1; fd&&id<depth; id++){
			if(cfg_files[id]&&!strcmp(cfg_files[id], config_file)){
				char chain[2048]={0};
				for(int jd=id; jd<=depth; jd++){
					if(!cfg_files[jd]) continue;
					const char *base=strrchr(cfg_files[jd], '/');
					strncat(chain, base?base+1:cfg_files[jd], sizeof(chain)-strlen(chain)-5);
					if(jd<depth) strncat(chain, " -> ", sizeof(chain)-strlen(chain)-1);
				}
				error("Include cycle: %s.\n", chain);
				cfg_depth--;
				fclose(fd); free(config_file); free(config_dir);
				return;
			}
		}
	}else{
		error("Configuration files are included more than %d levels deep.\n", CFG_MAXDEPTH);
	}
	int nline=0;//entries read from this file, for include=once
	while(1){
		if(fd){/*read from file*/
			if(!fgets(line, MAXLN, fd)) break;
		} else{/*read from string*/
			if(!config_line) break;
			char* p0=strchr(config_line, '\n');
			if(p0) *p0='\0'; //terminate string
			if(strscpy(line, config_line, sizeof(line))<0){
				error("Input line is too long. Please make MAXLN larger to accomodate.\n");break;
			}
			if(p0){
				*p0='\n'; //restore
				config_line=p0+1;//start of next line
			} else{
				config_line=NULL;//no more
			}
		}
		sline=squeeze(line);
		if(!sline||is_end(sline[0]))/*skip empty lines. */
			continue;
		if(sline){
			if((strlen(sline)+strlen(ssline))>=MAXLN){
				error("Input line is too long. Please make MAXLN larger to accomodate.\n");
			}
			strcat(ssline, sline);
		}
		/*lines ended with \ will continue on next line */
		if(ssline[strlen(ssline)-1]=='\\'){
			ssline[strlen(ssline)-1]='\0';
			continue;
		}
		char* eql=strchr(ssline, '=');
		char* colon=strchr(ssline, ':');
		if(eql&&colon&&colon<eql&&!prefix){//key: name=value ... gives names to values (see enum_add())
			colon[0]='\0';
			char *key=ssline;
			strtrim(&key);
			if(!key||!key[0]){
				error("Line '%s' is invalid: no key before ':'.\n", line);
			}else{
				enum_add(key, colon+1);
			}
			ssline[0]='\0';
			continue;
		}
		if(!eql){//no equal sign
			if(strlen(ssline)>2 && ssline[0]=='_'&&ssline[1]=='_'){
				/*if(!strcmp(ssline, "__reset__")){
					if(nstore){
						info("Erasing all records.\n");
						erase_config();
					}
					countnew=0;
					countold=0;
				}*/
				ssline[0]='\0';
				continue;
			}else if(!prefix&&!check_suffix(ssline, ".conf")){
				char *line2=ssline;
				strtrim(&line2);
				if(!block_marker(line2, NULL, 0, priority)){
					error("Input (%s) is not valid.\n", ssline);
				}
				ssline[0]='\0';
				continue;
			}else if(!check_suffix(ssline, ".conf")){
				error("Input (%s) is not valid.\n", ssline);
			}
		}else if(eql==ssline){
			error("Input (%s) should not start with =", ssline);
			ssline[0]='\0';//skip the line if error() returns.
			continue;
		}
		int append=0;
		int replace=0;//this indicates a replacement entry
		if(eql){
			if(eql[-1]=='+'){
				append=1;//append to key
				eql[-1]='\0';
			}else if(eql[-1]=='-'){
				append=-1;//remove from key
				eql[-1]='\0';
			}else if(eql[1]=='='){//equivalent keys:old==new keys
				replace=1;
				eql[1]=' ';
				if(eql[2]=='>'){
					eql[2]=' ';
					replace=2;
				}
			}else if(eql[1]=='>'){//old=>new keys
				replace=2;
				eql[1]=' ';
			}
			eql[0]='\0';
		}
		char* var0=ssline;
		strtrim(&var0);
		const char* var=eql?var0:"include";//key name
		char* value=eql?(eql+1):var0; //key value
		strtrim(&value);

		if(!var||strlen(var)==0){
			error("Line '%s' is invalid\n", line);
		} else if(eql&&!prefix&&!append&&!replace&&block_marker(var, value, 1, priority)){
			//started a block
		} else if(!strcmp(var, "path")||!strcmp(var, "PATH")){
			char* val2=strextract(value);
			if(config_dir&&val2[0]!='/'&&val2[0]!='~'){//not absolute path, make it relative to config_dir
				char *tmp=val2;
				val2=stradd(config_dir, "/", tmp, NULL);
				free(tmp);
			}
			dbg("addpath %s.\n", val2);
			addpath2(99, "%s", val2);
			free(val2);
		} else if(!strncmp(var, "MAOS_", 5)){
			//This is environment variable.
			if(!value){
				unsetenv(var);//not effective for read_sys_env()
			}else{
				setenv(var, value, 1);
				read_sys_env();
			}
		} else if(!strcmp(var, "include")&&eql&&!mystrcmp(value, "once")&&strlen(value)==4){
			//include=once: this file may be included only once
			if(!fd||nline>0){
				error("%s: include=once must be the first entry of a .conf file.\n", fd?config_file:"input");
			}else{
				const char *name=strrchr(config_file, '/'); name=name?name+1:config_file;
				const char *by=NULL;
				for(int id=depth-1; id>0&&!by; id--){
					if(id<CFG_MAXDEPTH&&cfg_files[id]){ by=strrchr(cfg_files[id], '/'); by=by?by+1:cfg_files[id]; }
				}
				if(!by) by="the command line";
				int found=-1;
				for(int io=0; io<nonce; io++){
					if(!strcmp(once_files[io], config_file)) found=io;
				}
				if(found>=0){//skip the file: reading it again would reset the values changed since
					warning("%s is included again by %s, but only once is allowed (include=once; first by %s). Skipped.\n",
						name, by, once_by[found]);
					ssline[0]='\0';
					break;
				}else{
					once_files=myrealloc(once_files, nonce+1, char*);
					once_by=myrealloc(once_by, nonce+1, char*);
					once_files[nonce]=mystrdup(config_file);
					once_by[nonce]=mystrdup(by);
					nonce++;
				}
			}
		} else if(!strcmp(var, "include")){//also covers !eql case
			/*dbg("Opening embeded config file %s\n",value); */
			char* embeded=strextract(value);
			if(embeded){
				if(strcmp(embeded, config_in)){
					//a file included from the command line has the same level as its key=value entries
					open_config_full(embeded, prefix, priority, index, fd?level+1:level);
				}else{
					warning("Recursive inclusion: %s includes %s. Ignored.\n", config_in, embeded);
				}
				free(embeded);
			}
		} else{
			char var2[512];
			if(!prefix&&!replace&&key_old_prefix(var, var2, sizeof(var2))){
				warning("%s is renamed to %s.\n", var, var2);
				var=var2;
			}
			STORE_T* store=mycalloc(1, STORE_T);
			if(prefix){
				store->key=stradd(prefix, var, NULL);
				store->prefix=1;
			} else if(blk_group!=-1&&!replace){//in a block: key of the element
				const group_t *grp=&groups[blk_group];
				const size_t len=strlen(grp->name);
				if(append){
					error("%s: use = instead of += or -= in block %s of %s.\n", var, grp->names[grp->n-1], grp->name);
				}
				char key2[512];
				if(!strncmp(var, grp->name, len)&&var[len]=='.'){//powfs.key -> powfs<i>.key
					snprintf(key2, sizeof(key2), "%s%d%s", grp->name, grp->n-1, var+len);
				}else{//wfs.key -> powfs<i>.wfs.key
					snprintf(key2, sizeof(key2), "%s%d.%s", grp->name, grp->n-1, var);
				}
				store->key=strdup(key2);
				store->block=1;
			} else{
				store->key=strdup(var);
				const char *dot=strchr(var, '.');
				int ig;
				if(dot&&(ig=group_find(var, dot-var, 0))!=-1){
					if(append){
						if(groups[ig].n){
							error("%s: cannot use += or -= for %s, which is set in blocks (%s.new).\n", var, groups[ig].name, groups[ig].name);
						}
						groups[ig].appended=1;
					}else if(!replace&&priority!=-1&&groups[ig].reset&&!groups[ig].n){
						groups[ig].arrays=1;
					}
				}
			}

			if(value&&strlen(value)>0){
				store->data=strdup(value);
			} else{
				store->data=NULL;
			}
			if(replace){
				store->flag=-1;
				store->renamed=replace==2;
			}else{
				store->flag=0;
			}
			store->priority=priority;
			if(prefix||index<0){//a file named by a key (at its position), or a base read before all (position 0)
				store->index=index<0?0:index;
			}else if(priority!=-1){
				store->index=++current_index;
			}
			store->vindex=store->index;
			if(prefix&&store->key){//the key without the prefix (e.g., llt.focus outside the blocks) set before the file is named
				STORE_T tmp2;
				tmp2.key=(char *)var;
				void *found2=tfind(&tmp2, &MROOT, key_cmp);
				const STORE_T *old2=found2?*(STORE_T **)found2:NULL;
				if(old2&&!old2->prefix&&old2->flag!=-1&&old2->index<store->index){
					prefix_before(old2, store, config_in);
				}
			}
			void* entryfind=tfind(store, &MROOT, key_cmp);
			if(entryfind && priority!=-1){/*key found, check whether it is renamed.*/
				STORE_T* oldstore=*(STORE_T**)entryfind;
				if(oldstore->flag==-1){//a replacement entry
					if(oldstore->data&&oldstore->data[0]!=0&&oldstore->data[0]!='('){
						if(oldstore->renamed) warning("%s has been renamed to %s.\n", store->key, oldstore->data);
						free(store->key);store->key=NULL;
						if(!store->data||strcmp(store->data, oldstore->data)){//this is not an replacement entry
							store->key=strdup(oldstore->data);
							entryfind=tfind(store, &MROOT, key_cmp);//search again
						}else{
							store->flag=-1;
							entryfind=NULL;
						}
					}else{
						warning("%s is no longer needed %s.\n", store->key, oldstore->data?oldstore->data:"");
						free(store->key); store->key=NULL;
						entryfind=NULL;
					}
				}
			}
			if(entryfind){
				STORE_T *oldstore=*(STORE_T **)entryfind;
				if(prefix&&!oldstore->prefix&&oldstore->flag!=-1&&oldstore->index<store->index){
					prefix_before(oldstore, store, config_in);
				}
			 	if(append){
					/*append (append=1) or remove (append=-1) new value with/from old value for arrays. 
					both have to start/end with [/] */
					const long nolddata=oldstore->data?(long)strlen(oldstore->data):0;
					const long nnewdata=store->data?(long)strlen(store->data):0;
					if(nolddata>0 && (oldstore->data[0]!='['||oldstore->data[nolddata-1]!=']')){
						error("olddata='%s' should be entirely encapsulated by [].\n", oldstore->data);
					} else if(nnewdata<2||store->data[0]!='['||store->data[nnewdata-1]!=']'){
						error("newdata='%s' should be entirely encapsulated by [].\n", store->data?store->data:"");
					} else{
						if(append==1 && (nolddata==0||oldstore->dflt)){//old value is empty or a default: take the new value.
							free(oldstore->data);
							oldstore->data=store->data; store->data=NULL;
							oldstore->dflt=0;
						}else if(append==1){//append
							oldstore->data=myrealloc(oldstore->data, (nolddata+nnewdata), char);
							oldstore->data[nolddata-1]=oldstore->data[nolddata-2]=='['?0:' ';
							strncat(oldstore->data, store->data+1, nnewdata-1);
						}else if(append==-1){//remove
							//the removed values must start at a token boundary
							if(nolddata>=nnewdata && !strncmp(oldstore->data+(nolddata-nnewdata+1), store->data+1, nnewdata-1)
								&& strchr(" ,[", oldstore->data[nolddata-nnewdata])){
								char *ptmp=oldstore->data+(nolddata-nnewdata+1);
								while(ptmp>oldstore->data && ptmp[-1]==' ') ptmp--;
								ptmp[0]=']';
								ptmp[1]=0;
							}else{
								error("Cannot remove %s from the end of %s\n", store->data, oldstore->data?oldstore->data:"");
							}
						}else{
							error("Invalid value: append=%d\n", append);
						}
					}
					//the result takes the position and level of the entry that changes it
					oldstore->index=oldstore->vindex=store->index;
					oldstore->priority=store->priority;
					oldstore->prefix=store->prefix;
				} else if(!append){//check if the values are identical
					if(((oldstore->data==NULL||store->data==NULL)&&(oldstore->data!=store->data))||
							((oldstore->data!=NULL&&store->data!=NULL)&&strcmp(oldstore->data, store->data))){
						if(store_newer(oldstore, store)){//the entry read later prevails (only for a file named by a key, read at the position of that key)
							if(!fd){
								dbg("Not overriding %-20s\t%10s by %s\n", store->key, oldstore->data, store->data);
							}
						} else{//Replace value if different.
							if(!fd && priority>oldstore->priority){//Print if not default
								dbg("Overriding %-20s\t%10s --> %s\n", store->key, oldstore->data, store->data);
							}
							free(oldstore->data);/*free old value */
							oldstore->data=store->data; store->data=NULL;/*move pointer of new value. */
							oldstore->priority=store->priority;
							oldstore->index=oldstore->vindex=store->index;
							oldstore->prefix=store->prefix;
							oldstore->dflt=0;
						}
					}else if(!store_newer(oldstore, store)){
						//The same value given again later: it takes the new position, so that it still prevails over the
						//records read before it (e.g., powfs0.nwfs given with the value of its block over a later array
						//powfs.nwfs in a conf file). It keeps its level, so that a file that includes the defaults again
						//does not make them set by the user, and the position of its value (vindex), where a file named
						//by it is read.
						oldstore->index=store->index;
					}
				}
				countold++;
			}else if(store->key){/*key may be NULL if it is declared obsolete.*/
				if(!tsearch(store, &MROOT, key_cmp)){
					error("Error inserting to tree\n");
				}
				countnew++;
				if(store->flag!=-1){
					nstore++;
				}
				store=NULL;//consumed by the tree.
			}
			if(store){
				free(store->data);
				free(store->key);
				free(store);
			}
		}
		ssline[0]='\0';
		nline++;
	}
	/*
	if(strcmp(config_in, "changes.conf")){
		info("loaded %3d (%3d new) records from '%s'\n", countnew+countold, countnew, fd?config_file:"command line");
	}else{
		dbg("loaded %3d (%3d new) records from '%s'\n", countnew+countold, countnew, fd?config_file:"command line");
	}*/
	(void)countnew; (void)countold;
	if(blk_group!=-1&&blk_depth==depth){
		error("%s: block %s of %s is not ended with %s.end.\n", fd?config_file:"input",
			groups[blk_group].names[groups[blk_group].n-1], groups[blk_group].name, groups[blk_group].name);
		blk_group=-1;
	}
	if(depth<CFG_MAXDEPTH) cfg_files[depth]=NULL;
	cfg_depth--;
	if(fd){
		fclose(fd);
	}
	free(config_file);
	free(config_dir);
#undef MAXLN
}
/**
   Open config_in (a .conf file or key=value string) and load the entries
   with given priority. See open_config_full().

   @param[in] config_in The .conf file to read, or a string of key=value entries.
   @param[in] priority Priorities of keys.
*/
void open_config(const char *config_in, int priority){
	open_config_full(config_in, NULL, priority, 0, 0);
}
/**
   Open a config file as a base of the entries read so far: its entries are
   placed before all others (see store_newer()), so that those override it, as
   if it had been read first. Used by skyc to complete a partial config file
   given with -c by maos.conf.

   @param[in] config_in The .conf file to read.
   @param[in] priority Level of its keys.
*/
void open_config_base(const char *config_in, int priority){
	open_config_full(config_in, NULL, priority, -1, 0);
}
/**
   Load config_in, the file given by element i of the array prekey (e.g., the
   laser launch telescope file of WFS type i in powfs.fnllt), with each key
   prefixed by prefix (e.g., powfs1. for llt.d -> powfs1.llt.d). The entries
   have the level of the record that sets the element (powfs1.fnllt, e.g.,
   from the block of the type, or powfs.fnllt) and are placed where its value
   was set, as if the file were included there: an entry read after it
   overrides them (e.g., llt.d in the block of the type after powfs.fnllt, or
   powfs1.llt.d on the command line). An entry of the same level read before it
   is an error; of a lower level, it is replaced with a warning (the file is
   named on the command line).
   close_config() saves the entries and comments out prekey.

   @param[in] config_in The .conf file to read, or a string of key=value entries.
   @param[in] prefix Prefix of each key.
   @param[in] prekey The array that gives the file name.
   @param[in] i The element of the array.
*/
void open_config_prefix(const char *config_in, const char *prefix, const char *prekey, int i){
	STORE_T tmp;
	char key[512];
	strscpy(key, prekey, sizeof(key));
	tmp.key=key;
	void *found=tfind(&tmp, &MROOT, key_cmp);
	const STORE_T *base=found?*(STORE_T **)found:NULL;
	const char *dot=strchr(prekey, '.');
	if(dot){
		snprintf(key, sizeof(key), "%.*s%d%s", (int)(dot-prekey), prekey, i, dot);
		found=tfind(&tmp, &MROOT, key_cmp);
		const STORE_T *elem=found?*(STORE_T **)found:NULL;
		if(elem&&(!base||store_newer(elem, base))) base=elem;
	}
	open_config_full(config_in, prefix, base?base->priority:0, base?base->vindex:0, 0);
	if(config_in&&config_in[0]&&dot){
		int i2=0;
		while(i2<nfile_key&&strcmp(file_keys[i2], prekey)) i2++;
		if(i2==nfile_key){
			file_keys=myrealloc(file_keys, nfile_key+1, char *);
			file_keys[nfile_key++]=strdup(prekey);
		}
	}
}
/**
   Old keys of the files loaded with a prefix, e.g., powfs0_llt.d: give the new
   key (powfs0.llt.d).

   @param[in] var The key.
   @param[out] out The new key.
   @param[in] nout Size of out.
   @return 1 if var is an old key, 0 otherwise.
*/
static int key_old_prefix(const char *var, char *out, size_t nout){
	const char *p=var;
	while(isalpha((unsigned char)p[0])) p++;
	if(p==var||!isdigit((unsigned char)p[0])) return 0;
	while(isdigit((unsigned char)p[0])) p++;
	if(p[0]!='_') return 0;
	const char *q=p+1;
	while(isalpha((unsigned char)q[0])) q++;
	if(q==p+1||q[0]!='.'||strlen(var)>=nout) return 0;
	strcpy(out, var);
	out[p-var]='.';
	return 1;
}
/**
   Get the record number of a key.

   Value of mark:
   1: mark the record as read.
   0: do not mark or check record existance
   -1:do not mark but error if record is not found.

   @param[in,out] key The key. Trimmed in place.
   @param[in] mark See above.
   @param[in] depth Number of ref: followed to reach key; more than CFG_MAXDEPTH is an error (a circular reference).
   @return Reference to the internal record (following ref: references), or NULL if not found. Do not free.
*/
static const STORE_T* getrecord_ref(char* key, int mark, int depth){
	STORE_T store;
	void* found=NULL;
	strtrim(&key);
	if(!key||!key[0]){
		error("A key is empty (e.g., the key of ref:).\n");
		return NULL;
	}
	store.key=key;
	if((found=tfind(&store, &MROOT, key_cmp))){
		if(mark>0){
			if((*(STORE_T**)found)->flag>0){
				error("%s is already used.\n", key);
			} else if((*(STORE_T **)found)->flag<0){
				error("%s should not be used.\n", key);//it is a change record.
			}
			(*(STORE_T**)found)->flag=1;
			nused++;
		}
		enum_apply(*(STORE_T**)found);
		const char* data=(*(STORE_T**)found)->data;
		if(!mystrcmp(data, "ref:")){
			//This key references another key's value
			if(depth>=CFG_MAXDEPTH){
				error("%s=%s: too many levels of ref: (a circular reference?).\n", key, data);
				return NULL;
			}
			char* key2=mystrdup(data+4);
			const STORE_T* refed=getrecord_ref(key2, -1, depth+1);
			free(key2);
			return refed;
		}
	} else if(mark){
		if(permissive()){
			warning("%s is not set in any .conf. Taken as 0 or empty (MAOS_PERMISSIVE=1).\n", key);
		}else{
			error("%s is not set in any .conf. Set MAOS_PERMISSIVE=1 to take it as 0 or empty.\n", key);
		}
	}
	return found?(*(STORE_T**)found):0;
}
/**
   Find a record. See getrecord_ref().
*/
static const STORE_T* getrecord(char* key, int mark){
	return getrecord_ref(key, mark, 0);
}
/**
   Get the value of a key. See getrecord().

   @param[in,out] key The key. Trimmed in place.
   @param[in] mark See getrecord().
   @return Reference to the internal value string, or NULL if not found. Do not free.
*/
static char *getrecord_data(char* key, int mark){
	const STORE_T *record=getrecord(key, mark);
	return record?record->data:0;
}
/**
   Get the record that overrides element i of the array key: the index follows
   the first component of the key, e.g., powfs1.dsa for element 1 of
   powfs.dsa. It applies if it is read after the array. It is marked as read either way.

   @param[in] key The key of the array, already trimmed.
   @param[in] i The element index (0 based).
   @return Reference to the internal record, or NULL if there is none or it does not apply. Do not free.
*/
static const STORE_T *getrecord_elem(const char *key, int i){
	const char *dot=strchr(key, '.');
	char key2[512];
	if(!dot||dot==key||snprintf(key2, sizeof(key2), "%.*s%d%s", (int)(dot-key), key, i, dot)>=(int)sizeof(key2)
		||!getrecord(key2, 0)){
		return NULL;
	}
	const STORE_T *elem=getrecord(key2, 1);
	char key3[512];
	strscpy(key3, key, sizeof(key3));
	const STORE_T *base=getrecord(key3, 0);
	if(base&&store_newer(base, elem)){
		if(elem->priority>0){//set by the user
			warning("%s=%s is replaced by %s, which is set after it.\n", key2, elem->data?elem->data:"", key);
		}else{
			dbg("Not overriding element %d of %s by %s=%s\n", i, key, key2, elem->data);
		}
		return NULL;
	}
	return elem;
}
/**
   Entries of an array value being assembled, separated by spaces (strings are quoted).
*/
typedef struct entries_t{
	char *p;   //the entries
	size_t n;  //length of p
	int count; //number of entries
	size_t nmax;//allocated size of p
}entries_t;
/**
   Append an entry.

   @param[in,out] out The entries.
   @param[in] s The entry.
*/
static void entries_add(entries_t *out, const char *s){
	const size_t len=strlen(s);
	if(out->n+len+2>out->nmax){//grow geometrically: an array may have many entries (n@count)
		out->nmax=(out->n+len+2)*2;
		out->p=(char *)realloc(out->p, out->nmax);
	}
	if(out->count) out->p[out->n++]=' ';
	memcpy(out->p+out->n, s, len+1);
	out->n+=len;
	out->count++;
}
/**
   Whether a value is a numerical array, judged by its first entry.

   @param[in] data The value. May be NULL.
   @return 1 if it is empty or starts with a number, 0 otherwise.
*/
static int value_isnum(const char *data){
	if(!data) return 1;
	while(isspace((unsigned char)data[0])||data[0]=='[') data++;
	if(!data[0]||data[0]==']'||isdigit((unsigned char)data[0])||strchr(".+-", data[0])) return 1;
	return (!mystrcmp(data, "inf")||!mystrcmp(data, "nan"))&&!isalnum((unsigned char)data[3]);
}
/**
   Parse a value with the parsers of the readers, as numbers or strings, and
   append its entries to out.

   @param[in,out] out The entries. NULL to only count them.
   @param[in] key The key, for messages.
   @param[in] data The value. May be NULL.
   @param[in] isstr 1: strings, 0: numbers.
   @param[in] pick Append only entry pick, or all entries if pick<0.
   @return The number of entries of the value.
*/
static int value_append(entries_t *out, const char *key, const char *data, int isstr, int pick){
	int count;
	if(isstr){
		char **val=NULL;
		count=readstr_strarr(&val, 0, 0, key, data);
		for(int i=0; i<count; i++){
			if(out&&(pick<0||pick==i)){
				const char *str=val[i]?val[i]:"";
				const char quote=strchr(str, '"')?'\'':'"';
				char *entry=(char *)malloc(strlen(str)+3);
				sprintf(entry, "%c%s%c", quote, str, quote);
				entries_add(out, entry);
				free(entry);
			}
			free(val[i]);
		}
		free(val);
	}else{
		double *val=NULL;
		count=readstr_numarr((void **)&val, NULL, NULL, 0, 0, M_DBL, key, data);
		for(int i=0; i<count; i++){
			if(out&&(pick<0||pick==i)){
				char entry[40];
				const double inv=1./val[i];
				if(fabs(inv)>1&&fabs(inv)<1e15&&inv==round(inv)&&1./inv==val[i]){//the inverse of an integer, as written in .conf files
					snprintf(entry, sizeof(entry), "%s1/%.0f", inv<0?"-":"", fabs(inv));
				}else{
					snprintf(entry, sizeof(entry), "%.15g", val[i]);
					if(strtod(entry, NULL)!=val[i]){//the shortest that reads back the same
						snprintf(entry, sizeof(entry), "%.17g", val[i]);
					}
				}
				entries_add(out, entry);
			}
		}
		free(val);
	}
	return count<0?0:count;
}
/**
   Keep the array of a group as read, which close_config() saves instead of
   the records it is assembled from.

   @param[in] key The key of the array.
   @param[in] data The value.
   @param[in] priority The highest priority of the records it is assembled from.
   @param[in] ig The index of the group.
*/
static void merged_add(const char *key, const char *data, int priority, int ig){
	STORE_T tmp;
	tmp.key=(char *)key;
	void *found=tfind(&tmp, &MERGED, key_cmp);
	STORE_T *store;
	if(found){
		store=*(STORE_T **)found;
		free(store->data);
	}else{
		store=mycalloc(1, STORE_T);
		store->key=strdup(key);
		if(!tsearch(store, &MERGED, key_cmp)){
			error("Error inserting to tree\n");
		}
	}
	store->data=strdup(data);
	store->priority=priority;
	store->index=ig;
	store->merged=2;
}
/**
   Assemble the value of an array from the blocks of a group (see group_t):
   - powfs.key: element i is powfs<i>.key if it overrides powfs.key (by
     priority and order), and otherwise the element i of powfs.key, which has
     one entry for each block, or a single entry used for all blocks (the
     default).
   - other keys set in the blocks, e.g., wfs.key: the concatenation of
     powfs<i>.wfs.key of all blocks, or wfs.key if it overrides all of them.
   An element may have several entries (e.g., powfs.wvl); they are concatenated.

   @param[in] key The key of the array, already trimmed.
   @param[in] mark Whether to mark the records as read.
   @param[out] found Set to 1 if the key is a group key or set in the blocks.
   @param[in] isstr 1: string array, 0: numerical array, -1: unknown (judged
   from the values). The values are parsed by the parsers of the readers and
   the entries written back, so factors and repeats (n@m) are handled.
   A single entry of a group key that is not set in the blocks is returned as
   is: the readers use it for all elements (see getrecord_value()). With mark,
   the records are marked as merged and the value kept for close_config()
   (see merged_add()).
   @return The newly allocated value, or NULL if not found or on error.
*/
static char *getrecord_block(const char *key, int mark, int *found, int isstr){
	*found=0;
	const char *dot=strchr(key, '.');
	if(!dot||!ngroup) return NULL;
	char key2[512];
	int ig=group_find(key, dot-key, 0);
	int member=0;
	if(ig>=0&&!groups[ig].n&&groups[ig].reset&&!groups[ig].appended&&!groups[ig].arrays){//reset and no element: empty unless set since
		strscpy(key2, key, sizeof(key2));
		const STORE_T *base=getrecord(key2, 0);
		if(!base||base->dflt){
			if(base&&mark) getrecord(key2, 1);
			if(mark){
				if(base) ((STORE_T *)base)->merged=1;
				merged_add(key2, "[]", base?base->priority:0, ig);
			}
			*found=1;
			return strdup("[]");
		}
		return NULL;
	}
	if(ig<0||!groups[ig].n){
		ig=-1;
		member=1;
		for(int jg=0; jg<ngroup&&ig==-1; jg++){
			for(int i=0; i<groups[jg].n; i++){
				snprintf(key2, sizeof(key2), "%s%d.%s", groups[jg].name, i, key);
				if(getrecord(key2, 0)){
					ig=jg;
					break;
				}
			}
		}
		if(ig==-1) return NULL;
	}
	const group_t *grp=&groups[ig];
	const int n=grp->n;
	char keyb[512];
	strscpy(keyb, key, sizeof(keyb));
	STORE_T tmp;
	tmp.key=keyb;
	void *found_base=tfind(&tmp, &MROOT, key_cmp);
	const STORE_T *base=found_base?*(STORE_T **)found_base:NULL;
	enum_apply((STORE_T *)base);
	const char *bdata=base?base->data:NULL;
	char *bref=NULL;
	if(bdata&&!mystrcmp(bdata, "ref:")){//the value of another key, which may also be assembled
		char key3[512];
		strscpy(key3, bdata+4, sizeof(key3));
		int found3=0;
		bref=getrecord_block(key3, 0, &found3, isstr);
		bdata=found3?bref:getrecord_data(key3, 0);
	}
	const STORE_T **elem=mycalloc(n, const STORE_T *);
	int nnewer=0;
	int priority=base?base->priority:0;//of the records it is assembled from
	for(int i=0; i<n; i++){
		if(member){
			snprintf(key2, sizeof(key2), "%s%d.%s", grp->name, i, key);
		}else{
			snprintf(key2, sizeof(key2), "%s%d%s", grp->name, i, dot);
		}
		elem[i]=getrecord(key2, 0);
		if(!elem[i]) continue;
		if(mark) ((STORE_T *)elem[i])->merged=1;
		if(!base||store_newer(elem[i], base)){
			nnewer++;
			if(elem[i]->priority>priority) priority=elem[i]->priority;
			if(mark) getrecord(key2, 1);
		}else if(mark&&elem[i]->flag<=0){//overridden by base: may be marked already (readcfg_ignore())
			if(elem[i]->priority>0&&!elem[i]->block){//an element set by the user
				warning("%s=%s is replaced by %s, which is set after it.\n", key2, elem[i]->data?elem[i]->data:"", keyb);
			}
			getrecord(key2, 1);
		}
	}
	if(!base&&!nnewer){
		free(elem);
		return NULL;
	}
	*found=1;
	if(base&&mark){
		getrecord(keyb, 1);
		((STORE_T *)base)->merged=1;
	}
	if(base&&!nnewer){//not set in the blocks, or overrides all of them
		char *ans=strdup(bdata?bdata:"");
		if(mark) merged_add(keyb, ans, priority, ig);
		free(elem); free(bref);
		return ans;
	}
	if(isstr<0){//judge from the first value with entries
		const char *data=NULL;
		for(int i=0; i<n&&!data; i++){
			if(elem[i]&&elem[i]->data) data=elem[i]->data;
		}
		isstr=!value_isnum(data?data:bdata);
	}
	const int nbase=base?value_append(NULL, keyb, bdata, isstr, -1):0;
	entries_t out={NULL, 0, 0, 0};
	for(int i=0; i<n; i++){
		if(elem[i]&&(!base||store_newer(elem[i], base))){
			if(!value_append(&out, elem[i]->key, elem[i]->data, isstr, -1)&&!member&&isstr){
				entries_add(&out, "\"\"");//an empty string for this block
			}
		}else if(member){
			error("%s is not set in block %s of %s.\n", key, grp->names[i], grp->name);
		}else if(nbase==n||nbase==1){
			value_append(&out, keyb, bdata, isstr, nbase==n?i:0);
		}else if(nbase==0){
			if(isstr) entries_add(&out, "\"\"");
		}else{
			error("%s=%s: needs one entry for each block of %s (%d) or a single entry, to use for block %s.\n", key, bdata, grp->name, n, grp->names[i]);
		}
	}
	char *ans=(char *)malloc(out.n+3);
	sprintf(ans, "[%s]", out.p?out.p:"");
	if(mark) merged_add(keyb, ans, priority, ig);
	free(out.p); free(elem); free(bref);
	return ans;
}
/**
   Get the value of a key: assembled from the blocks of a group (see
   getrecord_block()), or the value of the record (see getrecord()).

   @param[in,out] key The key. Trimmed in place.
   @param[in] mark See getrecord().
   @param[out] block Set to the assembled value, which the caller frees, or NULL.
   @param[in,out] relax The relax parameter of the reader: set to at least 1
   for an assembled value, so that a single entry is used for all elements.
   May be NULL.
   @param[in] isstr 1: string array, 0: numerical array, -1: unknown (see getrecord_block()).
   @return The value. Do not free.
*/
static const char *getrecord_value(char *key, int mark, char **block, int *relax, int isstr){
	int found=0;
	strtrim(&key);
	*block=getrecord_block(key, mark, &found, isstr);
	if(found){
		if(relax&&*relax<1) *relax=1;
		return *block;
	}
	return getrecord_data(key, mark);
}
/**
   Apply the overrides of single elements (see getrecord_elem()) to an array
   of numbers read from key.

   @param[in,out] ret The array of n numbers.
   @param[in] n Number of elements.
   @param[in] type Data type (M_INT, M_LONG, M_DBL, or M_FLT).
   @param[in] key The key of the array.
*/
static void readcfg_elem_num(void *ret, int n, int type, const char *key){
	const size_t size=type==M_INT?sizeof(int):(type==M_LONG?sizeof(long):(type==M_DBL?sizeof(double):sizeof(float)));
	for(int i=0; i<n; i++){
		const STORE_T *elem=getrecord_elem(key, i);
		if(!elem) continue;
		void *val=NULL;
		if(readstr_numarr(&val, NULL, NULL, 0, 0, type, elem->key, elem->data)==1){
			memcpy((char *)ret+i*size, val, size);
		}else{
			error("%s=%s: needs a single value for element %d of %s.\n", elem->key, elem->data?elem->data:"", i, key);
		}
		free(val);
	}
}
/**
   Apply the overrides of single elements (see getrecord_elem()) to an array
   of strings read from key. An empty value sets the element to NULL.

   @param[in,out] ret The array of n strings.
   @param[in] n Number of elements.
   @param[in] key The key of the array.
*/
static void readcfg_elem_str(char **ret, int n, const char *key){
	for(int i=0; i<n; i++){
		const STORE_T *elem=getrecord_elem(key, i);
		if(!elem) continue;
		char **val=NULL;
		int count=readstr_strarr(&val, 0, 0, elem->key, elem->data);
		if(count>1){
			error("%s=%s: needs a single value for element %d of %s.\n", elem->key, elem->data, i, key);
		}else{
			free(ret[i]);
			ret[i]=count?val[0]:NULL;
			if(count) val[0]=NULL;
		}
		for(int j=0; j<count; j++){
			free(val[j]);
		}
		free(val);
	}
}
/**
   Check whether a have a record of a key.

   @param[in] format The printf style format of the key, followed by its arguments.
   @return 1 if the key exists, 0 otherwise.
*/
int readcfg_peek(const char* format, ...){
	/*Check whether key exists */
	format2key;
	return getrecord(key, 0)?1:0;
}
/**
   Check the size of an array input

   @param[in] format The printf style format of the key, followed by its arguments.
   @return Number of entries in the value, or 0 if the key does not exist.
*/
int readcfg_peek_n(const char* format, ...){
	format2key;
	char *block=NULL;
	const char *sdata=getrecord_value(key, 0, &block, NULL, -1);
	if(!sdata){
		free(block);
		return 0;
	}
	const char* startptr=strchr(sdata, '[');
	const char* endptr=strchr(sdata, ']');
	if(!startptr) startptr=sdata;
	if(!endptr) endptr=startptr+strlen(sdata)-1;
	const char* quote=strchr(startptr, '"');
	int count=0;
	if(quote&&quote<endptr){/*this is string array */
		char** ret=NULL;
		count=readstr_strarr(&ret, 0, 0, key, sdata);
		for(int i=0; i<count; i++){
			free(ret[i]);
		}
		free(ret);
	} else{/*this is numerical array */
		void* ret=NULL;
		count=readstr_numarr(&ret, NULL, NULL, 0, 0, M_REAL, key, sdata);
		free(ret);
	}
	free(block);
	return count;
}
/**
   Whether the record of key1 overrides that of key2 (see store_newer()).

   @param[in] key1 The first key.
   @param[in] key2 The second key.
   @return 1 if key1 exists and key2 does not or is read earlier.
*/
int readcfg_peek_override(const char *key1, const char *key2){
	char k1[512], k2[512];
	strscpy(k1, key1, sizeof(k1));
	strscpy(k2, key2, sizeof(k2));
	const STORE_T *s1=getrecord(k1, 0);
	const STORE_T *s2=getrecord(k2, 0);
	return s1&&(!s2||store_newer(s1, s2));
}
/**
   Number of blocks of a group (see group_t), e.g., the WFS types (powfs).

   @param[in] group The name of the group, e.g., powfs.
   @return The number of blocks, or -1 if the group does not use blocks (and
   is not reset without setting its arrays with = or +=).
*/
int readcfg_peek_nblock(const char *group){
	int ig=group_find(group, strlen(group), 0);
	if(ig<0||(!groups[ig].n&&(!groups[ig].reset||groups[ig].appended||groups[ig].arrays))) return -1;
	return groups[ig].n;
}
/**
   Ignore an entry and do not warn if it does not exist.

   @param[in] format The printf style format of the key, followed by its arguments.
*/
void readcfg_ignore(const char *format, ...){
	format2key;
	int found=0;
	char *block=getrecord_block(key, 0, &found, -1);
	free(block);
	if(found){//also marks the entries of the blocks as used
		block=getrecord_block(key, 1, &found, -1);
		free(block);
	}else if(getrecord(key,0)){
		getrecord(key, 1);//mark as used.
	}//else: silently ignore non-existant input.
}
static const char *match_pattern=NULL;//pattern of readcfg_ignore_match() and readcfg_unused_match().
static char *match_found=NULL;//the keys found by readcfg_unused_match(), separated by ", ".
/**
   twalk() callback that marks the unused default records (priority 0) that match match_pattern as used.
*/
static void ignore_match(const void *key, VISIT which, int level){
	(void)level;
	if(which==leaf||which==postorder){
		STORE_T *store=*((STORE_T **)key);
		if(!store->flag&&!store->priority&&!fnmatch(match_pattern, store->key, 0)){
			store->flag=1;
			nused++;
		}
	}
}
/**
   Ignore all unused default entries (priority 0: the default and main config
   files) whose keys match a shell wildcard pattern (fnmatch()), e.g., the
   parameters of a component that is not present. Those set by the user are kept
   unused (see readcfg_unused_match()).

   @param[in] pattern The pattern, e.g., "powfs*.llt.*".
*/
void readcfg_ignore_match(const char *pattern){
	match_pattern=pattern;
	if(MROOT) twalk(MROOT, ignore_match);
	match_pattern=NULL;
}
/**
   twalk() callback that collects the unused records set by the user (priority>0) that match match_pattern.
*/
static void unused_match(const void *key, VISIT which, int level){
	(void)level;
	if(which==leaf||which==postorder){
		const STORE_T *store=*((STORE_T **)key);
		if(!store->flag&&store->priority>0&&!fnmatch(match_pattern, store->key, 0)){
			char *tmp=match_found?stradd(match_found, ", ", store->key, NULL):strdup(store->key);
			free(match_found);
			match_found=tmp;
		}
	}
}
/**
   Find the unused entries set by the user (priority>0) whose keys match a shell
   wildcard pattern (fnmatch()), e.g., the parameters of a component that is not
   present, to report them before close_config().

   @param[in] format The printf style format of the pattern, followed by its arguments.
   @return The keys of such entries in key order, separated by ", " (to be freed), or NULL if none.
*/
char *readcfg_unused_match(const char *format, ...){
	format2key;
	match_pattern=key;
	match_found=NULL;
	if(MROOT) twalk(MROOT, unused_match);
	char *ans=match_found;
	match_pattern=NULL;
	match_found=NULL;
	return ans;
}
/**
   Return priority value of the record

   @param[in] format The printf style format of the key, followed by its arguments.
   @return The priority, or 0 if the key does not exist.
*/
int readcfg_peek_priority(const char *format, ...){
	format2key;
	const STORE_T *store=getrecord(key, 0);
	return store?store->priority:0;
}
/**
   Return index value of the record

   @param[in] format The printf style format of the key, followed by its arguments.
   @return The input order index, or 0 if the key does not exist.
*/
int readcfg_peek_index(const char *format, ...){
	format2key;
	const STORE_T *store=getrecord(key, 0);
	return store?store->index:0;
}
/**
   Obtain a raw value from the key.

   @param[in] format The printf style format of the key, followed by its arguments.
   @return Reference to the internal value string with surrounding quotes and spaces skipped (the end is not truncated), or NULL if not found. Do not free.
*/
const char* readcfg_raw(const char* format, ...){
	format2key;
	const STORE_T* store=getrecord(key, 1);
	return store?trim_string(store->data, NULL):0;
}
/**
   Obtain a string value from the key.

   @param[in] format The printf style format of the key, followed by its arguments.
   @return Newly allocated string with surrounding quotes removed, or NULL if not found or empty; the caller frees it.
*/
char* readcfg_str(const char* format, ...){
	format2key;
	char* data=NULL;
	const STORE_T* store=getrecord(key, 1);
	const char* sdata=store?store->data:0;
	if(sdata&&strlen(sdata)>0){
		data=strextract(sdata);
	}
	return data;
}

/**
   Read as an lmat.

   @param[in] n Number of elements requested. 0 means no limit.
   @param[in] relax Whether fewer entries are permitted: 0 no, 1 only if a single entry is given, 2 any number. Missing entries are copied from last.
   @param[in] format The printf style format of the key, followed by its arguments.
   @return Newly allocated lmat, or NULL if not found or empty; the caller frees it.
*/
lmat *readcfg_lmat(int n, int relax, const char *format, ...){
	format2key;
	long* val=NULL;
	int nx=0, ny=0;
	char *block=NULL;
	const char *data=getrecord_value(key, 1, &block, &relax, 0);
	if(!data){
		//warning("%s not found, assume 0.\n", key);
		return NULL;
	}
	readstr_numarr((void**)&val, &nx, &ny, n, relax, M_LONG, key, data);
	lmat* res=NULL;
	if(nx && ny){
		res=lnew_do(nx, ny, val, mem_new(val));
		if(!block && n>0 && PN(res)==n) readcfg_elem_num(P(res), n, M_LONG, key);
	}else{
		free(val);//empty, or invalid if error() returned
	}
	free(block);
	return res;
}
/**
   Read as a dmat. It can be a file name or an array.

   @param[in] n Number of elements requested. 0 means no limit.
   @param[in] relax Whether fewer entries are permitted and filled with the last value: 0 no, 1 only if a single entry is given, 2 any number.
   @param[in] key The key that needs the value. Used for error messages.
   @param[in] str The input value string.
   @return Newly allocated dmat, or NULL if str is NULL or empty; the caller frees it.
*/
dmat* readstr_dmat(int n, int relax, const char *key, const char *str){
	if(!str){
		return NULL;
	}
	dmat* res=NULL;
	char* fn=strextract(str);
	if(check_suffix(fn, ".bin.gz")||check_suffix(fn, ".fits.gz")||
		check_suffix(fn, ".bin")||check_suffix(fn, ".fits")){
		if(!(res=dread("%s", fn))){
			error("%s: read file %s failed\n", key, fn);
		}
		if(n>0 && PN(res)!=n){
			if((relax==2&& n>0) || (relax==1 && n==1)){//resize and fill remaining values
				long n2=PN(res);
				dresize(res, n, 1);
				for(long i=n2; i<n; i++){
					P(res,i)=P(res,n2-1);
				}
			}else{
				error("%s=%s: need %d values, got %ld instead.\n", key, fn, n, PN(res));
			}
		}
	} else{
		int nx=0, ny=0;
		real* val=NULL;
		readstr_numarr((void**)&val, &nx, &ny, n, relax, M_REAL, key, fn);
		if(nx&&ny){
			res=dnew_do(nx, ny, val, mem_new(val));
		}else{
			free(val);//empty, or invalid if error() returned
		}
	}
	free(fn);
	return res;
}

/**
   Read as a dmat. It can be a file name or an array.

   @param[in] n Number of elements requested. 0 means no limit.
   @param[in] relax Whether fewer entries are permitted: 0 no, 1 only if a single entry is given, 2 any number. Missing entries are copied from last.
   @param[in] format The printf style format of the key, followed by its arguments.
   @return Newly allocated dmat, or NULL if not found or empty; the caller frees it.
*/
dmat* readcfg_dmat(int n, int relax, const char* format, ...){
	format2key;
	char *block=NULL;
	const char *data=getrecord_value(key, 1, &block, &relax, 0);
	dmat *res=readstr_dmat(n, relax, key, data);
	if(!block && n>0 && PN(res)==n) readcfg_elem_num(P(res), n, M_REAL, key);
	free(block);
	return res;
}

/**
   Read string array of len elements

   @param[in,out] ret The string array. If len is nonzero and *ret is set, it is pre-allocated with len entries; otherwise it is allocated. The caller frees it.
   @param[in] len Max number of values to read. 0 means no limit.
   @param[in] relax Whether fewer entries are permitted: 0 no, 1 only if a single entry is given, 2 any number. Missing entries are copied from last.
   @param[in] format The printf style format of the key, followed by its arguments.
   @return Number of entries read, not including those copied when relax is set.
*/
int readcfg_strarr(char*** ret, int len, int relax, const char* format, ...){
	format2key;
	char *block=NULL;
	const char *data=getrecord_value(key, 1, &block, &relax, 1);
	int count=readstr_strarr((char ***)ret, len, relax, key, data);
	if(!block && len>0 && count==len) readcfg_elem_str(*ret, len, key);
	free(block);
	return count;
}

/**
   Read integer array of len elements

   @param[in,out] ret The integer array. If len is nonzero, it may be pre-allocated with len entries; otherwise it is allocated. The caller frees it.
   @param[in] len Max number of values to read. 0 means no limit.
   @param[in] relax Whether fewer entries are permitted: 0 no, 1 only if a single entry is given, 2 any number. Missing entries are copied from last.
   @param[in] format The printf style format of the key, followed by its arguments.
   @return Number of values in *ret, including those filled when relax is set, or -1 on error.
*/
int readcfg_intarr(int** ret, int len, int relax, const char* format, ...){
	format2key;
	char *block=NULL;
	const char *data=getrecord_value(key, 1, &block, &relax, 0);
	int count=readstr_numarr((void**)ret,  NULL, NULL, len, relax,  M_INT, key, data);
	if(!block && len>0 && count==len) readcfg_elem_num(*ret, len, M_INT, key);
	free(block);
	return count;

}
/**
   Read real array of len elements

   @param[in,out] ret The real array. If len is nonzero, it may be pre-allocated with len entries; otherwise it is allocated. The caller frees it.
   @param[in] len Max number of values to read. 0 means no limit.
   @param[in] relax Whether fewer entries are permitted: 0 no, 1 only if a single entry is given, 2 any number. Missing entries are copied from last.
   @param[in] format The printf style format of the key, followed by its arguments.
   @return Number of values in *ret, including those filled when relax is set, or -1 on error.
*/
int readcfg_dblarr(real **ret, int len, int relax, const char *format, ...){
	format2key;
	char *block=NULL;
	const char *data=getrecord_value(key, 1, &block, &relax, 0);
	int count=readstr_numarr((void **)ret, NULL, NULL, len, relax, M_REAL, key, data);
	if(!block && len>0 && count==len) readcfg_elem_num(*ret, len, M_REAL, key);
	free(block);
	return count;
}
/**
   Read integer value of the key specified by format. If not found, an error, or 0 with MAOS_PERMISSIVE=1.
   Errors if the value is not an integer.

   @param[in] format The printf style format of the key, followed by its arguments.
   @return The integer value.
*/
int readcfg_int(const char* format, ...){
	format2key;
	char* val;
	char* endstr;
	double ans=0;//double, not real, so that the range check is exact in single precision
	if(!(val=getrecord_data(key, 1))){
		ans=0;//getrecord_data() reported it
	}else if(isnan(ans=readstr_num(key, val, &endstr))||endstr[0]!='\0'||!(fabs(ans)<=INT_MAX)||(ans-(int)ans)!=0){
		error("Invalid data: %s=%s\n", key, val);
		ans=0;
	}
	return (int)ans;
}
/**
   Read real value of the key specified by format. If not found, an error, or 0 with MAOS_PERMISSIVE=1.

   @param[in] format The printf style format of the key, followed by its arguments.
   @return The real value.
*/
real readcfg_dbl(const char* format, ...){
	format2key;
	char *data; 
	char *endstr;
	real ans=0;
	if(!(data=getrecord_data(key, 1))){
		ans=0;//getrecord_data() reported it
	}else if(isnan(ans=readstr_num(key, data, &endstr))||endstr[0]!='\0'){
		error("Invalid data: %s=%s\n", key, data);
	}
	return ans;
}

/**
   Read a number that may be followed by a unit, e.g., 10s.

   @param[in] unit The unit accepted after the number (blanks allowed in between).
   @param[out] has_unit Set to 1 if the value has the unit, 0 otherwise.
   @param[in] format The printf style format of the key, followed by its arguments.
   @return The number without the unit, or 0 if the key is not found.
*/
real readcfg_dbl_unit(const char *unit, int *has_unit, const char* format, ...){
	format2key;
	char *data;
	char *endstr=NULL;
	real ans=0;
	*has_unit=0;
	if(!(data=getrecord_data(key, 1))){
		return 0;//getrecord_data() reported it
	}
	ans=readstr_num(key, data, &endstr);
	if(!isnan(ans)){
		while(isspace((unsigned char)endstr[0])) endstr++;
		const size_t nunit=unit?strlen(unit):0;
		if(nunit&&!strncmp(endstr, unit, nunit)){
			*has_unit=1;
			endstr+=nunit;
			while(isspace((unsigned char)endstr[0])) endstr++;
		}
	}
	if(isnan(ans)||endstr[0]!='\0'){
		error("Invalid data: %s=%s (a number, optionally followed by %s)\n", key, data, unit?unit:"");
	}
	return ans;
}

/**
   Read dcell from the file whose name is the value of the key specified by
   format. Returns NULL if the key does not exist.

   @param[in] format The printf style format of the key, followed by its arguments.
   @return Newly allocated dcell, or NULL; the caller frees it.
*/
dcell* readcfg_dcell(const char* format, ...){
	format2key;
	const char* str=getrecord_data(key, 1);
	if(str){
		return dcellread("%s", str);
	} else{
		return NULL;
	}
}
/**
   Whether the .conf file fn, or a file it includes, starts with include=once,
   which marks the base files of a complete configuration (e.g., sim.conf). Only
   the include= entries are read.
*/
static int config_has_once(const char *fn, int depth){
	if(depth>CFG_MAXDEPTH) return 0;
	char *path=search_file(fn, 0);
	if(!path) return 0;
	FILE *fp=fopen(path, "r");
	free(path);
	if(!fp) return 0;
	int ans=0;
	char line[4096];
	while(!ans&&fgets(line, sizeof(line), fp)){
		char *hash=strchr(line, '#'); if(hash) *hash='\0';
		char *p=line;
		while(isspace((int)*p)) p++;
		if(strncmp(p, "include", 7)) continue;
		p+=7;
		while(isspace((int)*p)) p++;
		if(*p!='=') continue;
		p++;
		while(isspace((int)*p)||*p=='"'||*p=='\'') p++;
		char *e=p+strlen(p);
		while(e>p&&(isspace((int)e[-1])||e[-1]=='"'||e[-1]=='\'')) e--;
		*e='\0';
		if(!strcmp(p, "once")){
			ans=1;
		}else if(check_suffix(p, ".conf")){
			ans=config_has_once(p, depth+1);
		}
	}
	fclose(fp);
	return ans;
}
/**
   A complete .conf file given first on the command line, without -c, is the
   main .conf file in place of the default one: it is complete if it, or a file it
   includes, has include=once (see docs/30_run.md).

   @param[in] cmd  The command line options, one per line, as parse_argopt() leaves them.
   @param[out] rest The options after the main .conf file, if one is returned.
   @return The main .conf file (to free), or NULL if the command line does not start with a complete one.
*/
char *readcfg_cmd_main(const char *cmd, const char **rest){
	if(!cmd) return NULL;
	while(isspace((int)*cmd)) cmd++;
	const char *end=strchr(cmd, '\n');
	const size_t n=end?(size_t)(end-cmd):strlen(cmd);
	if(n<=5||strncmp(cmd+n-5, ".conf", 5)) return NULL;
	char *fn=mystrndup(cmd, n);
	char *p=fn;
	strtrim(&p);
	if(p!=fn) memmove(fn, p, strlen(p)+1);
	if(strchr(fn, ' ')||strchr(fn, '=')||!config_has_once(fn, 0)){
		free(fn);
		return NULL;
	}
	if(rest) *rest=end?end+1:NULL;
	return fn;
}
