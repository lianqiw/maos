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
#include "readcfg.h"
/**
   Routines to read .conf type config files. Each entry is composed of a key and
   a value. The entries are maintained in a tree. Each entry can be
   retrieved from the key.
*/
/**
   Compatibility mode: old keys are automatically renamed to new keys.
*/
DEF_ENV_FLAG(PERMISSIVE, 0)

static void* MROOT=NULL;
static char* default_config=NULL;
typedef struct STORE_T{
	char* key;    //Name of the entry
	char* data;   //Value of the entry
	int index;	  //Input order. Records entered later has more priority.
	int priority;//Priority of the entry. -1: a replacement entry. 0: default, larger: higher priority
	int flag;    //-1: a replacement entry. 0: not used. 1: used once. Others: error happens.
	int prefix;  //whether this is prefix'ed entry.
	int block;   //1: set in a block (see group_t).
	int dflt;    //1: a default of a group at its reset, replaced (not appended to) by +=.
	int renamed; //1: a replacement entry (old=>new) that warns when the old key is used.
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
}group_t;
#define NGROUP_MAX 8
static group_t groups[NGROUP_MAX];
static int ngroup=0;
static int blk_group=-1;//group of the open block. -1: none
static int blk_depth=0; //depth of the file that opened the block
static int blk_nested=0;//blocks opened by files included in the open block (ignored)
static int cfg_depth=0; //depth of the file being read
static int key_old_prefix(const char *var, char *out, size_t nout);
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
/**
   twalk() callback that saves each record to fpout and checks for unused or
   multiply used records.

   @param[in] key Pointer to the STORE_T pointer of the node.
   @param[in] which The node visit order.
   @param[in] level Unused.
*/
static void print_key(const void* key, VISIT which, int level){
	const STORE_T* store=*((const STORE_T**)key);
	(void)level;
	if((which==leaf||which==postorder) && store->flag!=-1){
		if(fpout){
			fprintf(fpout, "%s%s=%s\n", store->priority>0?"":"#", store->key, (store->data&&strcmp(store->data, "ignore"))?store->data:"");
			
		}
		if(store->flag!=1&&(!store->data||strcmp(store->data, "ignore"))){
			if(store->flag==0){
				if(!store->priority||PERMISSIVE||!strncmp(store->key, "dbg.", 4)){
					warning("%s is not recognized, value is %s\n", store->key, store->data);
				} else{
					error("%s is not recognized, value is %s. Set env MAOS_PERMISSIVE=1 to ignore the error.\n", store->key, store->data);
				}
			} else if(store->flag>1){
				if(PERMISSIVE){
					warning("%s is used %d times\n", store->key, store->flag);
				} else{
					error("%s is used %d times. Set env MAOS_PERMISSIVE=1 to ignore the error.\n", store->key, store->flag);
				}
			}
		}
	}
}
/**
   twalk() callback that deletes and frees leaf records.

   @param[in] key Pointer to the STORE_T pointer of the node.
   @param[in] which The node visit order.
   @param[in] level Unused.
*/
static void delete_leaf(const void* key, VISIT which, int level){
	(void)level;
	if(which==leaf){
		STORE_T* store=*((STORE_T**)key);
		tdelete(store, &MROOT, key_cmp);
		free(store->key);
		free(store->data);
		free(store);
	}
}
/**
   Delete all configuration records and reset the readcfg state.
*/
void erase_config(){
	while(MROOT){
		twalk(MROOT, delete_leaf);
	}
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
}
/**
   Whether record a overrides record b: higher priority, or the same priority
   and entered later.
*/
static int store_newer(const STORE_T *a, const STORE_T *b){
	return a->priority>b->priority||(a->priority==b->priority&&a->index>b->index);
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
}
/**
   Handle the lines that start, end, or reset a block: group.new=name,
   group.end, and group.reset. The latter two may also have an empty value
   (group.end=), which is needed on the command line, where entries are
   separated at =.

   @param[in] var The key (or the whole line if there is no =).
   @param[in] value The value.
   @param[in] eql Whether the line has =.
   @return 1 if the line is handled, 0 otherwise.
*/
static int block_marker(const char *var, const char *value, int eql){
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
			if(ig>=0) group_reset(ig);
		}
		return 1;
	}
	return 0;
}
/**
   Save all configs to file and check for unused config options.

   @param[in] format The printf style format of the output file name, followed by its arguments. NULL to skip saving.
*/
void close_config(const char* format, ...){
	format2fn;
	const char* fnout=format?fn:NULL;
	if(MROOT){
		dbg("Used %ld of %ld supplied keys\n", nused, nstore);
		if(fnout&&strlen(fnout)>0&&!disable_save) fpout=fopen(fnout, "w");
		if(fpout && default_config) fprintf(fpout, "include=%s\n", default_config);
		twalk(MROOT, print_key);
		if(fpout){ fclose(fpout); fpout=NULL; }
	}
	erase_config();
}

/**
   Start the read config process by opening .conf files and fill the entries in
   a hash table. A key has a priority or 0 or higher. A new key with same or
   higher priority can override previous entry. priority is 0 for default configurations. -1 indicates optional configuration file that fails silently.

   @param[in] config_in The .conf file to read, or a string of key=value entries.
   @param[in] prefix If not NULL, prefix the key with this.
   @param[in] priority Priorities of keys.
   @param[in] index Only when prefix is set. Initial entry index.
   @param[in] level Embedding level.
*/
static void open_config_full(const char* config_in, const char* prefix, int priority, const int index, const unsigned int level){
	if(!config_in) return;
	if(!changes_loaded){//on first call, load changes.conf
		changes_loaded=1;
		open_config_full("changes.conf", NULL, -1, 0, 0);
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
		priority++;//make direct entries higher priority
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
	}else if(!strcmp(config_in, "changes.conf")){
		dbg("Loaded change records from changes.conf\n");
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
				if(!block_marker(line2, NULL, 0)){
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
		} else if(eql&&!prefix&&!append&&!replace&&block_marker(var, value, 1)){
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
		} else if(!strcmp(var, "include")){//also covers !eql case
			/*dbg("Opening embeded config file %s\n",value); */
			char* embeded=strextract(value);
			if(embeded){
				if(strcmp(embeded, config_in)){
					//if conf file is included from command line, reduce its priority
					open_config_full(embeded, prefix, fd?priority:priority-1, index, fd?level+1:level);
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
				if(append&&dot&&(ig=group_find(var, dot-var, 0))!=-1){
					if(groups[ig].n){
						error("%s: cannot use += or -= for %s, which is set in blocks (%s.new).\n", var, groups[ig].name, groups[ig].name);
					}
					groups[ig].appended=1;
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
			if(prefix){
				store->index=index;
			}else if(priority!=-1){
				store->index=++current_index;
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
				} else if(!append){//check if the values are identical
					if(((oldstore->data==NULL||store->data==NULL)&&(oldstore->data!=store->data))||
							((oldstore->data!=NULL&&store->data!=NULL)&&strcmp(oldstore->data, store->data))){
						if(oldstore->priority>priority || (oldstore->priority==priority && oldstore->index>store->index)){//Entry with higher priority, or the same priority and entered later, prevails.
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
							oldstore->index=store->index;
							oldstore->dflt=0;
						}
					}else if(!fd&&!(oldstore->priority>priority||(oldstore->priority==priority&&oldstore->index>store->index))){
						//The same value given again directly (key=value, not in a file, so that a file that
						//includes the defaults again does not make them set by the user) with higher priority
						//or later: it takes the place of the old entry, so that it still prevails over the
						//records compared with it (e.g., powfs0.nwfs given with the value of its block over a
						//later array powfs.nwfs in a conf file).
						oldstore->priority=store->priority;
						oldstore->index=store->index;
						oldstore->dflt=0;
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
   Load config_in, the file given by element i of the array prekey (e.g., the
   laser launch telescope file of WFS type i in powfs.fnllt), with each key
   prefixed by prefix (e.g., powfs1. for llt.d -> powfs1.llt.d). The entries
   have the priority of the record that sets the element (powfs1.fnllt, e.g.,
   from the block of the type, or powfs.fnllt) and are entered before all
   others, so that an entry with the same key and the same or higher priority
   overrides them (e.g., llt.d in the block of the type, or powfs1.llt.d).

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
	open_config_full(config_in, prefix, base?base->priority:0, 0, 0);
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
   @return Reference to the internal record (following ref: references), or NULL if not found. Do not free.
*/
static const STORE_T* getrecord(char* key, int mark){
	STORE_T store;
	void* found=NULL;
	strtrim(&key);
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
		const char* data=(*(STORE_T**)found)->data;
		if(!mystrcmp(data, "ref:")){
			//This key references another key's value
			char* key2=mystrdup(data+4);
			const STORE_T* refed=getrecord(key2, -1);
			free(key2);
			return refed;
		}
	} else if(mark){
		warning("%s not found\n", key);
	}
	return found?(*(STORE_T**)found):0;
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
   powfs.dsa. It applies if it has higher priority than the array, or the same
   priority and is entered later. It is marked as read either way.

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
	if(base&&(base->priority>elem->priority||(base->priority==elem->priority&&base->index>elem->index))){
		dbg("Not overriding element %d of %s by %s=%s\n", i, key, key2, elem->data);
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
}entries_t;
/**
   Append an entry.

   @param[in,out] out The entries.
   @param[in] s The entry.
*/
static void entries_add(entries_t *out, const char *s){
	const size_t len=strlen(s);
	out->p=(char *)realloc(out->p, out->n+len+2);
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
				snprintf(entry, sizeof(entry), "%.17g", val[i]);
				entries_add(out, entry);
			}
		}
		free(val);
	}
	return count<0?0:count;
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
   is: the readers use it for all elements (see getrecord_value()).
   @return The newly allocated value, or NULL if not found or on error.
*/
static char *getrecord_block(const char *key, int mark, int *found, int isstr){
	*found=0;
	const char *dot=strchr(key, '.');
	if(!dot||!ngroup) return NULL;
	char key2[512];
	int ig=group_find(key, dot-key, 0);
	int member=0;
	if(ig>=0&&!groups[ig].n&&groups[ig].reset&&!groups[ig].appended){//reset and no element: empty unless set since
		strscpy(key2, key, sizeof(key2));
		const STORE_T *base=getrecord(key2, 0);
		if(!base||base->dflt){
			if(base&&mark) getrecord(key2, 1);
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
	for(int i=0; i<n; i++){
		if(member){
			snprintf(key2, sizeof(key2), "%s%d.%s", grp->name, i, key);
		}else{
			snprintf(key2, sizeof(key2), "%s%d%s", grp->name, i, dot);
		}
		elem[i]=getrecord(key2, 0);
		if(!elem[i]) continue;
		if(!base||store_newer(elem[i], base)){
			nnewer++;
			if(mark) getrecord(key2, 1);
		}else if(mark&&elem[i]->flag<=0){//overridden by base: may be marked already (readcfg_ignore())
			getrecord(key2, 1);
		}
	}
	if(!base&&!nnewer){
		free(elem);
		return NULL;
	}
	*found=1;
	if(base&&mark) getrecord(keyb, 1);
	if(base&&!nnewer){//not set in the blocks, or overrides all of them
		char *ans=strdup(bdata?bdata:"");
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
	entries_t out={NULL, 0, 0};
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
		void* ret;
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
   @return 1 if key1 exists and key2 does not or has lower priority or the same priority and is entered earlier.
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
   @return The number of blocks, or -1 if the group does not use blocks (and is not reset without +=).
*/
int readcfg_peek_nblock(const char *group){
	int ig=group_find(group, strlen(group), 0);
	if(ig<0||(!groups[ig].n&&(!groups[ig].reset||groups[ig].appended))) return -1;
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
static const char *ignore_pattern=NULL;//pattern of readcfg_ignore_match().
/**
   twalk() callback that marks the unused records that match ignore_pattern as used.
*/
static void ignore_match(const void *key, VISIT which, int level){
	(void)level;
	if(which==leaf||which==postorder){
		STORE_T *store=*((STORE_T **)key);
		if(!store->flag&&!fnmatch(ignore_pattern, store->key, 0)){
			store->flag=1;
			nused++;
		}
	}
}
/**
   Ignore all unused entries whose keys match a shell wildcard pattern (fnmatch()),
   e.g., the parameters of a component that is not present.

   @param[in] pattern The pattern, e.g., "powfs*.llt.*".
*/
void readcfg_ignore_match(const char *pattern){
	ignore_pattern=pattern;
	if(MROOT) twalk(MROOT, ignore_match);
	ignore_pattern=NULL;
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
   Read integer value of the key specified by format. Warns and returns 0 if not found.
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
		warning("%s not found, assume 0.\n", key);
		ans=0;
	}else if(isnan(ans=readstr_num(key, val, &endstr))||endstr[0]!='\0'||!(fabs(ans)<=INT_MAX)||(ans-(int)ans)!=0){
		error("Invalid data: %s=%s\n", key, val);
		ans=0;
	}
	return (int)ans;
}
/**
   Read real value of the key specified by format. Warns and returns 0 if not found.

   @param[in] format The printf style format of the key, followed by its arguments.
   @return The real value.
*/
real readcfg_dbl(const char* format, ...){
	format2key;
	char *data; 
	char *endstr;
	real ans=0;
	if(!(data=getrecord_data(key, 1))){
		warning("%s not found, assume 0.\n", key);
		ans=0;
	}else if(isnan(ans=readstr_num(key, data, &endstr))||endstr[0]!='\0'){
		error("Invalid data: %s=%s\n", key, data);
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
