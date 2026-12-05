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
#include <sys/stat.h>
#include <sys/types.h>
#include <limits.h>
#include <dirent.h>
#include "common.h"
#include "process.h"
#include "path.h"
#include "misc.h"
#include "thread.h"
#include "scheduler_client.h"
/**
   This file contains function managing the searching path for files, behaves
   like PATH in POSIX systems.*/

/**
   The linked list to store path where we look for files.
*/
typedef struct PATH_T{
	char* path;
	int priority;
	struct PATH_T* next;
}PATH_T;
/**privately maintained path to locate config files.*/
static PATH_T* PATH=NULL;
PNEW(mutex_path);
/**
   Add a directory to path. Higher priority is searched first. An existing
   entry is moved forward if the new priority is higher, otherwise it is kept
   with its priority.

   @param[in] priority Priority of the directory.
   @param[in] format printf-style format of the directory name, followed by its arguments.
*/
void addpath2(int priority, const char *format, ...){
	format2fn;
	char* abspath=myabspath(fn);
	if(!fn||!abspath||!isdir(abspath)){
		warning("Path not found: path=%s; abspath=%s; Ignored.\n", fn, abspath);
		free(abspath);
		return;
	}
	LOCK(mutex_path);
	PATH_T **curr;
	int replace=0;
	//an existing entry with higher or equal priority is kept. Otherwise it is removed and inserted again.
	for(curr=&PATH; *curr; curr=&(*curr)->next){
		if(!strcmp((*curr)->path, abspath)){
			PATH_T *old=*curr;
			if(old->priority>=priority){
				dbg2("Path already exists (%d)\n", old->priority);
				free(abspath);
				UNLOCK(mutex_path);
				return;
			}
			*curr=old->next;
			free(old->path);
			free(old);
			replace=1;
			break;
		}
	}
	//insert before the first entry with priority not higher than priority.
	PATH_T **ins;
	for(ins=&PATH; *ins && (*ins)->priority>priority; ins=&(*ins)->next);
	dbg("Path is %s: %s (%d)\n", replace?"moved":"added", abspath, priority);
	PATH_T *node=mycalloc(1, PATH_T);
	node->path=abspath;
	node->priority=priority;
	node->next=*ins;
	*ins=node;
	UNLOCK(mutex_path);
}
/**
   Add each subdirectory of dir (not hidden ones, and not recursively) to path, in alphabetical order. Used for
   the folders of the configuration files, so that they are found by name wherever they are.
   @param[in] priority Priority of the subdirectories.
   @param[in] dir The directory.
*/
void addpath_subdirs(int priority, const char *dir){
	struct dirent **list=NULL;
	int n=dir?scandir(dir, &list, NULL, alphasort):-1;
	for(int i=0; i<n; i++){
		if(list[i]->d_name[0]!='.'){
			char fn[PATH_MAX];
			snprintf(fn, sizeof(fn), "%s/%s", dir, list[i]->d_name);
			if(isdir(fn)){
				addpath2(priority, "%s", fn);
			}
		}
		free_default(list[i]);//allocated by scandir with the libc malloc
	}
	free_default(list);
}
/**
   Add a directory to path with default priority of 0.

   @param[in] path Directory name.
*/
void addpath(const char *path){
	addpath2(0, "%s", path);
}
/**
   Remove a directory from path.

   @param[in] path Directory name.
*/
void rmpath(const char* path){
	char *abspath=myabspath(path);
	LOCK(mutex_path);
	for(PATH_T **curr=&PATH;*curr;){
		PATH_T *node=*curr;
		if(!strcmp(node->path, abspath)){/*found */
			*curr=node->next;
			free(node->path);
			free(node);
			break;
		}else{
			curr=&node->next;
		}
	}
	UNLOCK(mutex_path);
	free(abspath);
}
/**
   Print the current search path for configuration files.
*/
void printpath(void){
	if(PATH){
		info("PATH is :\n");
		for(PATH_T* ia=PATH;ia;ia=ia->next){
			info("%s\n", ia->path);
		}
	}
}
/**
   Empty the search path and free its memory.
*/
void freepath(void){
	LOCK(mutex_path);
	for(PATH_T* ia=PATH;ia;ia=PATH){
		PATH=ia->next;
		free(ia->path);
		free(ia);
	}
	UNLOCK(mutex_path);
}
/**
   Try to find a file in path and return its absolute filename if exist, NULL
   otherwise.

   @param[in] fn filename to search
   @param[in] current search current folder
   @return Newly allocated file name, or NULL if not found; the caller frees it.
*/
char* search_file(const char* fn, int current){
	if(!fn) return NULL;
	char* fnout=NULL;
	if(fn[0]=='/'){//absolute path
		return exist(fn)?strdup(fn):NULL;
	}else if(current && exist(fn)){//allow current path.
		fnout=myabspath(fn);
	} else{
		PATH_T* ia;
		char fntmp[PATH_MAX];
		LOCK(mutex_path);
		for(ia=PATH;ia;ia=ia->next){
			size_t np=strlen(ia->path);
			if(snprintf(fntmp, sizeof(fntmp), "%s%s%s", ia->path, (np>0&&ia->path[np-1]!='/')?"/":"", fn)>=(int)sizeof(fntmp)){
				continue;//too long
			}
			if(exist(fntmp)){
				if(!fnout){
					fnout=strdup(fntmp);
				} else if(strcmp(fnout, fntmp)){
					dbg("Found multiple %s. Will use %s and ignore %s.\n", fn, fnout, fntmp);
				}
			}
		}
		UNLOCK(mutex_path);
	}
	return fnout;
}

/**
   Find the directory that hold the configuration files.

   @param[in] name "maos" for maos, "skyc" for skyc.
   @return Newly allocated directory name, or NULL if not found; the caller frees it.
*/

char* find_config(const char* name){
	const char* maos_config_path=getenv("MAOS_CONFIG_PATH");
	char* config_path=NULL;
	if(!exist(config_path)&&DIREXE[0]){
	/*If not found, try the folder that contains the exe*/
		free(config_path);
		config_path=stradd(DIREXE, "/config/", name, NULL);
	}
	if(!exist(config_path)&&maos_config_path){
		free(config_path);
		config_path=stradd(maos_config_path, "/config/", name, NULL);
		if(!exist(config_path)){
			free(config_path);
			config_path=stradd(maos_config_path, "/", name, NULL);
		}
	}
	if(!exist(config_path)&&exist(SRCDIR)){
	/*If not specified, assume it is in the source tree*/
		free(config_path);
		config_path=stradd(SRCDIR, "/config/", name, NULL);
	}

	if(!exist(config_path)&&HOME){
	/*If not found, try .aos folder*/
		free(config_path);
		config_path=stradd(HOME, "/.aos/config-", PACKAGE_VERSION, "/", name, NULL);
	}
	if(!exist(config_path)){
		free(config_path);
		config_path=NULL;
		warning("Unable to determine the path to the configuration files.\n");
		warning("Tried %s/config/%s\n", SRCDIR, name);
		warning("Tried %s/config/%s\n", DIREXE, name);
		warning("Tried %s/.aos/config-%s/%s\n", HOME, PACKAGE_VERSION, name);
		warning("Please set env MAOS_CONFIG_PATH=/path/to/config");
	}
	return config_path;
}
