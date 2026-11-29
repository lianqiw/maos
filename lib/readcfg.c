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
		while(config_in[0]!=0 && (config_in[0]=='/' || isspace((unsigned char)*config_in))){
			config_in++;//skip leading space.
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
			STORE_T* store=mycalloc(1, STORE_T);
			if(prefix){
				store->key=stradd(prefix, var, NULL);
				store->prefix=1;
			} else{
				store->key=strdup(var);
			}

			if(value&&strlen(value)>0){
				store->data=strdup(value);
			} else{
				store->data=NULL;
			}
			if(replace){
				store->flag=-1;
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
						if(replace==2) warning("%s has been renamed to %s.\n", store->key, oldstore->data);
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
						if(append==1 && nolddata==0){//old value is empty: take the new value.
							free(oldstore->data);
							oldstore->data=store->data; store->data=NULL;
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
						if(oldstore->priority>priority || oldstore->index>store->index){//Entry with higher priority or entered later prevails.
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
						}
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
   Load config_in with each key prefixed by prefix. The priority and index are
   taken from the existing record prekey so that the new entries override in
   the same order as prekey.

   @param[in] config_in The .conf file to read, or a string of key=value entries.
   @param[in] prefix Prefix of each key.
   @param[in] prekey The existing key whose priority and index are used.
*/
void open_config_prefix(const char *config_in, const char *prefix, const char *prekey){
	open_config_full(config_in, prefix, readcfg_peek_priority("%s",prekey), readcfg_peek_index("%s",prekey), 0);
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
	const STORE_T* store=getrecord(key, 0);
	if(!store||!store->data) return 0;
	const char* sdata=store->data;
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
	return count;
}
/**
   Ignore an entry and do not warn if it does not exist.

   @param[in] format The printf style format of the key, followed by its arguments.
*/
void readcfg_ignore(const char *format, ...){
	format2key;
	if(getrecord(key,0)){
		getrecord(key, 1);//mark as used.
	}//else: silently ignore non-existant input.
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
	char *data;
	if(!(data=getrecord_data(key, 1))){
		//warning("%s not found, assume 0.\n", key);
		return NULL;
	}
	readstr_numarr((void**)&val, &nx, &ny, n, relax, M_LONG, key, data);
	lmat* res=NULL;
	if(nx && ny){
		res=lnew_do(nx, ny, val, mem_new(val));
	}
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
	return readstr_dmat(n, relax, key, getrecord_data(key, 1));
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
	return readstr_strarr((char ***)ret, len, relax, key, getrecord_data(key, 1));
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
	return readstr_numarr((void**)ret,  NULL, NULL, len, relax,  M_INT, key, getrecord_data(key, 1));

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
	return readstr_numarr((void **)ret, NULL, NULL, len, relax, M_REAL, key, getrecord_data(key, 1));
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
	real ans=0;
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
