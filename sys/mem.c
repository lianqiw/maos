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
#ifndef _GNU_SOURCE
#define _GNU_SOURCE //For RTLD_NEXT in linux
#endif
#include <signal.h>
#include <unistd.h>
#include <search.h>
#ifndef __CYGWIN__
#include <execinfo.h>
#endif
#include <sys/stat.h>
#include <sys/time.h> //setitimer
#include <errno.h>
#include <fcntl.h>
#include <dlfcn.h>
/**indicate that signal is caught.*/
int signal_caught=0;
#define IN_MEM_C 1
#include "mem.h"
#include "thread.h"
#include "scheduler_client.h"
#include "process.h"
#include "misc.h"
/*
  Record allocated memory and their nelem.  Warn if some memory is not freed.
  Notice that the pointer return by tsearch and the pointer passwd to the
  function called by twalk is the addess of the tree node, which points to the
  key. so **key is required.

  We use the backtrace to see the chain of calling when memory is
  allocated. This is better than using BASEFILE, __LINE__ which does not tell
  where the call from eventually from ans is not useful.

  2016-06-28: The memory debugging is switched on by environment various instead
  of statically compiled. This has another advantage is that when launched from
  matlab, the memory allocations are replaced by matlab equivalents to have
  matlab manage the memory during referencing..
  */

/**stores info about top level function call*/
__thread char funtrace[funtrace_len]={0};
#undef strdup
#undef strndup
void *(*calloc_default)(size_t, size_t)=NULL;
void *(*malloc_default)(size_t)=NULL;
void *(*realloc_default)(void *, size_t)=NULL;
void  (*free_default)(void *)=NULL;

/*void* (*calloc_custom)(size_t, size_t);
void* (*malloc_custom)(size_t);
void* (*realloc_custom)(void*, size_t);
void  (*free_custom)(void*);
*/
int MEM_VERBOSE=0;
int MEM_DEBUG=DEBUG+0;
int MEM_FUNTRACE=0;
/**default is 0; override with MAOS_LOG_LEVEL; higher value has more output*/
int LOG_LEVEL=0;
static void print_mem_debug();
PNEW(mutex_deinit);

static unsigned int  memcnt=0;
static size_t memalloc=0, memfree=0;
/*max depth in backtrace */
#define DT 16 //matches funtrace_len/8

#define METHOD 1
#if METHOD == 1 //Use hash table
typedef struct{
	void *p;
	size_t size;
}memkey_t;
/**Call location of an allocation, at the same index as in memkey_all.*/
typedef struct{
	int nfunc;
	union{
		char funtrace[funtrace_len];//new way of recording initial call location (not yet used)
		void *func[DT];
	};
}memtrace_t;
memkey_t *memkey_all=NULL;
memtrace_t *memtrace_all=NULL;//only with MEM_DEBUG=1
unsigned int memkey_len=0; //should be all 1 at lower bits
unsigned int memkey_thres =0;
unsigned int memkey_maxadd=0;
unsigned int memkey_maxdel=0;
unsigned int memkey_notfound=0;
/**
   Enable or disable MEM_DEBUG. Prints the outstanding allocations if it was
   already enabled.

   @param[in] enabled 1: record the address, size, and call location
   (backtrace or funtrace) of each allocation; 2: record only the address and
   size, which is faster and uses less memory; 0: free the tables and
   disable.
*/
static void memkey_init(int enabled){
	if(memkey_len){
		print_mem_debug();
	}
	if(enabled && !memkey_len){
		memcnt=0;
		memalloc=0;
		memfree=0;
		memkey_maxadd=0;
		memkey_maxdel=0;
		const unsigned int len=0x1FFFFFF;
		dbg("initializing memkey_all for %u of %lu bytes\n", len, sizeof(memkey_t));
		memkey_all=(memkey_t*)calloc_default(len+1, sizeof(memkey_t));
		if(enabled==1){
			memtrace_all=(memtrace_t*)calloc_default(len+1, sizeof(memtrace_t));
		}
		memkey_thres=len>>1;
		//publish memkey_len only after the table is ready as it enables memkey_add/del in other threads.
		__atomic_store_n(&memkey_len, len, __ATOMIC_RELEASE);
		MEM_DEBUG=enabled;//enable after we setup.
	}else if(!enabled && memkey_len){
		MEM_DEBUG=enabled;//disable before we clean up.
		dbg("free memkey_all and disable MEM_DEBUG\n");
		memkey_len=0;
		memkey_thres=0;
		free(memkey_all);
		memkey_all=0;
		free(memtrace_all);
		memtrace_all=0;
	}
	
}
/**
   convert address to index. The address is shifted right until one of the
   last two bits is set (dropping the alignment zeros) and then masked by
   memkey_len.

   @param[in] p Memory address. Must not be NULL, which would loop forever.
   @return Hash index into memkey_all.
*/
static unsigned int addr2ind(void*p){
	unsigned long ind=(unsigned long)p;
	do{
		ind=ind>>1;
	}while(!(ind & 3));
	return (unsigned int)(ind&memkey_len);
}
/**
   add memory pointer to list

   memkey_all is an open addressing hash table with linear probing. Starting
   from addr2ind(p), the first empty slot is claimed with compare and swap of
   its p field, so that it is lock free among threads. The size and, with
   MEM_DEBUG=1, the call location (funtrace if set, otherwise the backtrace)
   are then recorded.
   memkey_maxadd tracks the longest probe, which bounds the search in
   memkey_del().

   @param[in] p Allocated memory address.
   @param[in] size Size of the allocation in bytes.
*/
static void memkey_add(void *p, size_t size){
	if(atomic_add_fetch(&memcnt, 1)>memkey_thres){
		memkey_thres=memcnt;
		dbg_once("memcnt=%u >= memkey_len=%u. Half slots are filled. please increase memkey_max.\n", memcnt, memkey_len);
	}
	__atomic_add_fetch(&memalloc, size, MEM_ORDER);
	unsigned int counter=0;
	for(unsigned int ind=addr2ind(p); counter<=memkey_len ; ind=(ind+1)&memkey_len, counter++){
		if(!memkey_all[ind].p){//found empty slot
			void *dummy=NULL;
			//try to occupy slot using CAS
			if(atomic_compare_exchange_n(&memkey_all[ind].p, &dummy, p)){//success
				memkey_all[ind].size=size;
				if(memtrace_all){
					memtrace_t *trace=&memtrace_all[ind];
					trace->nfunc=0;//the slot may be reused
					if(funtrace[0]){
						memcpy(trace->funtrace, funtrace, funtrace_len);
					} else{
#ifndef __CYGWIN__
						trace->nfunc=backtrace(trace->func, DT);
#else
						trace->funtrace[0]=0;
#endif
					}
				}
				/*raise memkey_maxadd atomically: a plain update by two threads
				  can lower it below a probe already used, so that memkey_del
				  stops early and reports the entry as not found (and leaked).*/
				unsigned int maxadd=__atomic_load_n(&memkey_maxadd, __ATOMIC_RELAXED);
				while(counter>maxadd){
					if(__atomic_compare_exchange_n(&memkey_maxadd, &maxadd, counter, 0, __ATOMIC_SEQ_CST, __ATOMIC_RELAXED)){
						if(counter>100){
							dbg("Max try is %u for add\n", counter);
						}
						break;
					}//else: maxadd is updated with the current value.
				}
				break;
			}//else: failed, occupied by another thread. Try next slot
		}
	}
}
/**
   Remove memory pointer from the list. Memory allocated from exterior library
   will not be found. We limit number of tries to avoid searching too much:
   slots from addr2ind(p) are probed up to memkey_maxadd steps (empty slots do
   not stop the search as entries may have been removed in between).

   @param[in] p Memory address being freed.
   @return Size of the recorded allocation in bytes, or 0 if not found.
*/
static size_t memkey_del(void *p){
	size_t size=0;
	unsigned int counter=0;
	int found=0;
	for(unsigned int ind=addr2ind(p); counter<=__atomic_load_n(&memkey_maxadd, __ATOMIC_SEQ_CST); ind=(ind+1)&memkey_len, counter++){
		if(memkey_all[ind].p==p){//found. no race condition can occure
			__atomic_add_fetch(&memfree, memkey_all[ind].size, MEM_ORDER);
			atomic_sub_fetch(&memcnt, 1);
			size=memkey_all[ind].size;
			__atomic_store_n(&memkey_all[ind].p, (void*)0, __ATOMIC_RELEASE);//release the slot after reading size
			found=1;
			break;
		}
	}
	if(counter>memkey_maxdel){
		memkey_maxdel=counter;
		if(memkey_maxdel>100){
			dbg("Max try is %u for del\n", memkey_maxdel);
		}
	}
	if(!found){
		__atomic_add_fetch(&memkey_notfound, 1, __ATOMIC_RELAXED);
		//dbg("%16p: unable to find after %u tries\n", p, memkey_maxadd);
		//print_backtrace();
	}
	return size;
}
/**
   Print memory that has been allocated but not freed (up to 50 records) along
   with their backtrace (with MEM_DEBUG=1). Used when MEM_DEBUG is enabled.
*/
static void print_mem_debug(){
	if(!memkey_len){
		dbg("MEM_DEBUG was not enabled, canceled.\n");
		return;
	}
	if(memkey_notfound) info3("%u memory is not found to delete.\n", memkey_notfound);
	if(!memcnt){
		info3("All allocated memory are freed.\n");
	} else{
		if(memalloc > memfree){
			info3("%u (%'lu B) allocated memory not freed. \n", memcnt, (memalloc-memfree));
		}
	}
	if(signal_caught){
		info3("Signal is caught, will not print detailed memory usage.\n");
	}else{
		unsigned int counter=0;
		int ans=0;
		for(unsigned int i=0; i<=memkey_len; i++){
			if(memkey_all[i].p){
				if(counter<50){
					counter++;
					info3("%p %9zuB", memkey_all[i].p, memkey_all[i].size);
					const memtrace_t *trace=memtrace_all?&memtrace_all[i]:NULL;
					if(trace&&trace->nfunc){
						int offset=trace->nfunc>8?1:0;
						if(ans||(ans=print_backtrace_symbol(trace->func, trace->nfunc-offset))){
							info3(" %p\n", memkey_all[i].p);
						}
					}else if(trace&&trace->funtrace[0]){
						info3(" %s\n", trace->funtrace);
					}else{
						info3("\n");
					}
				}else{
					info3("Stop after %u prints\n", counter);
					break;
				}
			}
		}
	}
}
#elif METHOD == 2 //linked list. unsolved race condition.
#error "Implementation is not complete. race condition not resolved" 
/*
	Head counter is added by 1 when popped.

	For a node
	* A freshly added node has a counter of 10. 
	* Counter is set to 0 when marked as deleted.
	* Counter is set to 1 when locked by a thread (for deletion).

	For a stack like usage, only the head can be pushed or popped. Push is easy
	as we own the node to be pushed. Pop is more involved as we need to make
	sure both the head and the node to pop is not modified.  Since the first
	node cannot be modified when the head is not modified, we only need to make
	sure the head has not been modified (check next alone is not sufficient) .
	We put a counter on the head and any pop will increment the counter by 1.

	For a list like usage, insert node is again straightforward as we owns the
	node to be inserted. To delete a node, we need to assign the next values of
	the node to the previous node which requires atomic operation on both the
	current node and previous node. This is not possible with single CAS. We
	need to have a way to *lock* or own the node to be deleted so that its value
	is modified, then do a CAS on the previous node. We need to also make sure
	the previous node is not modified (still points to current node). Delete a
	node may fail as the previous node may be changed by another thread. So we
	first mark a node as to be deleted (counter=0), then try to recycle it. To
	actually recycle a node, we first mark it as locked (counter=1), and do CAS
	on the previous node only if the previous node is not locked (counter!=1). 

	Steps to delete a node:
	1. Mark counter to = 0
	2. CAS counter from 0 to 1. Cancel if failed
	3. CAS previous code only if its counter is not 1. Keep its counter.

	When tranversing a list, also need to check for race condition that the node
	is deleted which will have next point the wrong list 

	NOTICE: The implementation does not yet support insert into the list.
	Requires avoid inserting after a node if its counter is 0 or 1.
 */
typedef struct{
	union {
		unsigned long state;
		struct{//in small indian machine, state takes value of next when counter=0
			unsigned int next;
			unsigned int counter;
		};
	};
}memhead_t;
typedef struct{
	memhead_t list;//first element so it can be casted to memkey_head
	void *p;
	size_t size;
	union{
		char funtrace[funtrace_len];//new way of recording initial call location (not yet used)
		struct{
			long nfunc;
			void *func[DT];
		}
	};
}memkey_t;

enum{
	S_DEL =0, //to be deleted
	S_LOCK=1, //locked
	S_IDLE=2, //free node
	S_USED=3  //used ndoe
};
unsigned int memkey_count=0;
unsigned int memkey_i=1;//start with 1.
unsigned int memkey_max=0;
memkey_t *memkey_all=NULL;
memhead_t memhead_idle={0L};
memhead_t memhead_used={0L};
/**
   Place to to the beginning of list.

   @param[in,out] head List head.
   @param[in] ind Index of the node in memkey_all to push.
*/
static void memhead_push(memhead_t *head, unsigned int ind){
	memkey_all[ind].list.next=head->next;
	do{
		if(memkey_all[ind].list.next==ind){//why can this happen?
			warning("ind=%u, head->next=%u, p=%p, counter=%u, %s\n", ind, memkey_all[ind].list.next, memkey_all[ind].p, memkey_all[ind].list.counter, head==&memhead_idle?"idle":"used");
			return;
		}
	}
	while(!atomic_compare_exchange_n(&(head->next), &memkey_all[ind].list.next, ind));
	
}
/**
   Remove memkey from beginning of list.

   @param[in,out] head List head.
   @return Index of the popped node, or 0 if the list is empty.
*/
static unsigned int memhead_pop(memhead_t *head){
	memhead_t key, key2;
	//compare both counter and pointer to make sure the node is not changed.
	key.counter=atomic_add_fetch(&(head->counter), 1);//increse the counter
	key.next=head->next;
	do{
		key2.counter=key.counter;
		key2.next=memkey_all[key.next].list.next;
	} while(!atomic_compare_exchange(&head->state, &key.state, &key2.state));
	
	return key.next;
}

/**
	Delete node i if the previous node is not locked and move it to the idle list.

	@param[in,out] head List head.
	@param[in] iprev Index of the previous node; 0 means head.
	@param[in] i Index of the node to delete.
	@return 1 if success, 0 otherwise.
*/
static int memhead_recycle(memhead_t *head, unsigned int iprev, unsigned int i){
	int ans=0;
	if(i==iprev){
		error("i=%u, iprev=%u; cancel\n", i, iprev);
		return ans;
	}
	//Check and lock current node to be deleted. Important
	unsigned int dummy=S_DEL;
	if(!atomic_compare_exchange_n(&memkey_all[i].list.counter, &dummy, S_LOCK)){
		return ans;//lock node failed. cancel operation. some other thread may have done it.
	}
	//After lock success, we owns node i so can modify its values.
	memhead_t *phead;
	memhead_t key, key2;
	if(iprev==0){//head
		phead=head;
	} else{
		phead=&memkey_all[iprev].list;
	}
	key.counter=phead->counter;//save and check its value
	//Only proceed if the previous node is not locked for delete (head is never marked as such)
	if(key.counter!=S_LOCK){
		key.next=i;//check link is right
		key2.counter=key.counter;//keep its value
		key2.next=memkey_all[i].list.next;
		if(i==memkey_all[i].list.next){
			warning("invalid list: i=%u, next=%u\n", i, memkey_all[i].list.next);
		}
		if(atomic_compare_exchange(&phead->state, &key.state, &key2.state)){//success
			//we already own the node i. Can directly modify its value.
			memkey_all[i].p=NULL;
			memkey_all[i].list.counter=S_IDLE;
			//no longer owns node i after the following step
			memhead_push(&memhead_idle, i);//recycle the node 
			atomic_sub_fetch(&memkey_count, 1);
			//info("%u delete succeed memkey_count=%u\n", i, memkey_count);
			ans=1;
		}//else: phead is changed due to insertion or it self is deleted.
	}//else phead is changed due to insertion or it self is deleted.
		//info("%u is not recycled prev is locked, counter=%u\n", i, key.counter);
	//}
	if(!ans){//failed to delete. unlock the node. set is back to pending recycle
		dummy=S_LOCK;
		if(!atomic_compare_exchange_n(&memkey_all[i].list.counter, &dummy, S_DEL)){
			dbg("%u unlock node failed.\n", i);
		}
	}
	return ans;
}

/**
   delete a node (first mark as delete then recycle nodes)

   @param[in] p Memory address to delete. If NULL, only recycle the deleted nodes.
*/
static void memkey_del(void *p){
	int done=0;
	memhead_t next={0L};
	unsigned int nretry=0;
	if(!p) info("recyling all\n");
retry:
	//mark node as delete if p is valid. Otherwise, just try recyle all deleted nodes
	for(unsigned int i=memhead_used.next, iprev=0; i&&!done; iprev=i, i=next.next){
		next=memkey_all[i].list;//copy both the conter and index
		if(next.counter==S_IDLE){
			nretry++;
			if(nretry<5){
				warning("node is deleted. Retry for %u times\n", nretry);
				goto retry;
			}
			warning("node %u is deleted. cancel for\n", i);
			break;
		}
		if(i&&next.next==i){
			error("i=%u == inext. counter=%u\n", i, next.counter);
			nretry++;
			if(nretry<5){
				goto retry;
			}
			break;
		}

		if(p && memkey_all[i].p==p){//found
			//Mark as current node as delete atomically (do we need atomic?)
			unsigned int counter=memkey_all[i].list.counter;
			while(counter>1&&!atomic_compare_exchange_n(&memkey_all[i].list.counter, &counter, S_DEL)){
				dbg("unexpected: mark delete failed: counter=%u\n", counter);
			}
			if(counter>1){//mark success.
				atomic_sub_fetch(&memcnt,1);
			}else{//Why would the following happen? counter is shown as 0
				//It seems this failure follows failure of memkey_push() which has ind==head->next which is not expected. p is the same as us.
				//It seems the same memory is used by two threads?
				warning("unexpected: mark delete %p at %u canceled: counter=%u\n", p, i, counter);
			}
			done=1;
		}
		if(!memkey_all[i].list.counter){//try recycle
			if(memhead_recycle(&memhead_used, iprev, i)){
				if(!p){
					info("Recycle %u failed\n", i);
				}
			}else{
				if(!p){
					warning("Recycle %u failed\n", i);
				}
			}
		}else if(!p){
			warning("unexpected: %u still has counter %u\n", i, memkey_all[i].list.counter);
		}

	}
	if(p && !done){//should never happen
		dbg("unexpected: %p is not found memcnt=%u, memkey_count=%u, nretry=%u\n", p, memcnt, memkey_count, nretry);
	}
}
/**
   Add a memkey

   @param[in] p Allocated memory address.
   @param[in] size Size of the allocation in bytes.
*/
static void memkey_add(void *p, size_t size){
	unsigned int ind;
	memalloc+=size;
	atomic_add_fetch(&memcnt, 1);
	atomic_add_fetch(&memkey_count, 1);
	int nretry=0;
retry:	
	ind=memhead_pop(&memhead_idle);
	if(!ind){
		ind=atomic_fetch_add(&memkey_i, 1);
		if(ind>=memkey_max){
			warning("All nodes are used. recycle unused\n");
			memkey_del(NULL);//recycle deleted nodes
			nretry++;
			if(nretry<2){
				goto retry;
			}else{
				error("Please increase memkey_max and recompile\n");
				return;
			}
		}
	}else{
		if(memkey_all[ind].list.counter!=S_IDLE){
			dbg("memkey_all[%u].p=%p should have counter=%u but is %u. Retry.\n", ind, memkey_all[ind].p, S_IDLE, memkey_all[ind].list.counter);
			goto retry;
		}
	}
	memkey_all[ind].p=p;
	memkey_all[ind].size=size;
	memkey_all[ind].list.counter=S_USED;
	if(funtrace[0]){
		memcpy(memkey_all[ind].funtrace, funtrace, funtrace_len);
	}else{
		memkey_all[ind].nfunc=backtrace(memkey_all[ind].func, DT);
	}
	memhead_push(&memhead_used, ind);
}

/**
   Print memory that has been allocated but not freed (up to 10 records) and the
   total memory usage. Used when MEM_DEBUG is enabled.
*/
void print_mem_debug(){
	unsigned int i;
	unsigned int print_count=0;
	unsigned int print_max=10;
	memkey_del(NULL);//recycle
	if(!memcnt){
		info3("All allocated memory are freed. %u not recycled\n", memkey_count);
	}else{
		info3("%u (%'lu B) allocated memory not freed. %u not recycled!!!\n", memcnt, (memalloc-memfree), memkey_count);
	}
	for(i=memhead_used.next; i; i=memkey_all[i].list.next){
		print_count++;
		if(print_count<print_max){
			info3("%9zuB (%.40s)", memkey_all[i].size, (char*)memkey_all[i].p);
			if(memkey_all[i].funtrace[0]){
				info3(" %s i=%u p=%p counter=%u\n", memkey_all[i].funtrace, i, memkey_all[i].p, memkey_all[i].list.counter);
			} else if(memkey_all[i].nfunc){
				int offset=memkey_all[i].nfunc>3?1:0;
				if(print_backtrace_symbol(memkey_all[i].func, memkey_all[i].nfunc-offset)){
					info3("print_backtrace_symbol failed, stop.\n");
					print_count=101;
				}
			}
		} else {
			info3("Stop after %d records\n", print_count);
			break;
		}
	}
	
	info3("Memory allocation is %lu kB, still in use %lu KB.\n", memalloc>>10, (memalloc-memfree)>>10);
}
/**
   Allocate the memory key table for memory accounting if enabled is set.

   @param[in] enabled Nonzero to allocate the memory key table; zero to free it.
*/
static void memkey_init(int enabled){
	if(enabled){
		memkey_max=1000000;
		memkey_all=calloc_default(memkey_max, sizeof(memkey_t));
		memhead_used.counter=S_USED;//start with 10
		memhead_idle.counter=S_USED;
	}else{
		free(memkey_all);
		memkey_all=NULL;
		memkey_max=0;
	}
}
#else
typedef struct{
	void *p;
	size_t size;
	union{
		char funtrace[funtrace_len];//new way of recording initial call location (not yet used)
		void *func[DT];
	};
	int nfunc;
}memkey_t;
PNEW(mutex_mem);
static void *MROOT=NULL;
/**reuses keys from MROOT.*/
static void *MSTATROOT=NULL;

typedef int(*compar)(const void *, const void *);
/**
   Compare two memory records by their call location (funtrace or backtrace).

   @param[in] pa First record.
   @param[in] pb Second record.
   @return Negative, zero, or positive as pa is ordered before, same as, or after pb.
*/
static int stat_cmp(const memkey_t *pa, const memkey_t *pb){
	if(!pa->nfunc&&!pb->nfunc){
		return strcmp(pa->funtrace, pb->funtrace);
	}
	if(pa->nfunc<pb->nfunc){
		return -1;
	} else if(pa->nfunc>pb->nfunc){
		return 1;
	}
	int nfunc=MIN(pa->nfunc, pb->nfunc);
	for(int i=0; i<nfunc; i++){
		if(pa->func[i]<pb->func[i]){
			return -1;
		} else if(pa->func[i]>pb->func[i]){
			return 1;
		}
	}
	return 0;
}
/**
   twalk() callback that merges records from the same call location into MSTATROOT.

   @param[in] key Pointer to the node pointer of the record.
   @param[in] which Visit type of the node.
   @param[in] level Unused.
*/
static void stat_usage(const void *key, VISIT which, int level){
	const memkey_t *key2=*((const memkey_t **)key);
	(void)level;
	//merge calls from the same location
	if(which==leaf||which==postorder){
		void *found;
		if(!(found=tfind(key2, &MSTATROOT, (compar)stat_cmp))){//not found
			if(!tsearch(key2, &MSTATROOT, (compar)stat_cmp)){
				warning("Error inserting to tree\n");
			}
		} else{
			(*(memkey_t **)found)->size+=key2->size;
		}
	}
}

static int print_count=0;
/**
   twalk() callback that prints a record (up to 100 records).

   @param[in] key Pointer to the node pointer of the record.
   @param[in] which Visit type of the node.
   @param[in] level Unused.
*/
static void print_usage(const void *key, VISIT which, int level){
	const memkey_t *key2=*((const memkey_t **)key);
	(void)level;
	if(which==leaf||which==postorder){
		print_count++;
		if(print_count<100){
			info3("%p(%9zu)", key2->p, key2->size);
			if(key2->funtrace[0]){
				info3(" %s\n", key2->funtrace);
			}else if(key2->nfunc){
				int offset=key2->nfunc>3?1:0;
				if(print_backtrace_symbol(key2->func, key2->nfunc-offset)){
					info3("print_backtrace_symbol failed, stop.\n");
					print_count=101;
				}
			} 
		} else if(print_count==100){
			info3("Stop after %d records\n", print_count);
		}
	}
}

/**
   Print memory that has been allocated but not freed, combining records with
   the same backtrace. Used when MEM_DEBUG is enabled.
*/
void print_mem_debug(){
	if(MROOT){
		info3("%u (%lu MB) allocated memory not freed!!!\n", memcnt, (memalloc-memfree)>>20);
		if(!signal_caught){
			print_count=0;
			twalk(MROOT, stat_usage);//walk over the recording tree and combine records with the same backtrace
			twalk(MSTATROOT, print_usage);//print results.
		} else{
			info3("Printing of not freed memory is enabled only when signal_caught=0.\n");
		}
	} else{
		info3("All allocated memory are freed.\n");
		if(memcnt>0){
			info3("Memory counter is still not zero: %u\n", memcnt);
		}
	}
	info3("Memory allocation is %lu kB, still in use %lu KB.\n", memalloc>>10, (memalloc-memfree)>>10);
}
/**
   Compare two memory records by address.

   @param[in] a First record.
   @param[in] b Second record.
   @return -1, 0, or 1 as the address of a is less than, equal to, or greater than that of b; 1 if either is NULL.
*/
static int key_cmp(const void *a, const void *b){
	void *p1, *p2;
	if(!a||!b) return 1;
	p1=((memkey_t *)a)->p;
	p2=((memkey_t *)b)->p;
	if(p1<p2) return -1;
	else if(p1>p2) return 1;
	else return 0;
}
/**
   Add a memory record to the tree.

   @param[in] p Allocated memory address.
   @param[in] size Size of the allocation in bytes.
*/
static void memkey_add(void *p, size_t size){
	if(!p){
		if(size){
			warning("memory allocation for %zu failed\n", size);
		}
		return;
	}

	memkey_t *key=(memkey_t *)calloc_default(1, sizeof(memkey_t));
	key->p=p;
	key->size=size;
	
	if(funtrace[0]){//do not use backtrace
		memcpy(key->funtrace, funtrace, funtrace_len);
	} else{
#ifndef __CYGWIN__
		dbg("Using backtrace\n");
		key->nfunc=backtrace(key->func, DT);//this step requires locking and severely limits multi-thread performance
#endif
	}
	LOCK(mutex_mem);
	if(tfind(key, &MROOT, key_cmp)){
		//print_backtrace();
		warning("%p already exists\n", p);
		free(key);
	} else{
		if(!tsearch(key, &MROOT, key_cmp)){
			warning("Error inserting to tree\n");
		} else{
			memcnt++;
			memalloc+=size;
		}
	}
	UNLOCK(mutex_mem);
}
/**
   Remove a memory record from the tree.

   @param[in] p Memory address being freed.
   @return Size of the recorded allocation in bytes, or 0 if not found.
*/
static size_t memkey_del(void *p){
	if(!p) return 0;
	size_t ans=0;
	void *found=0;
	memkey_t key;
	key.p=p;
	LOCK(mutex_mem);
	found=tfind(&key, &MROOT, key_cmp);
	if(found){
		memkey_t *key1=*(memkey_t **)found;/*the address of allocated memkey_t. */
		memfree+=key1->size;
		ans=key1->size;
		memcnt--;
		if(!tdelete(&key, &MROOT, key_cmp)){/*return parent. */
			warning("%p free: Record deleting error\n", p);
		}
		UNLOCK(mutex_mem);
		free_default(key1);
	} else{
		UNLOCK(mutex_mem);
		warning("%p free: Record not found\n", p);
	}
	return ans;
}

/**
   Not used for this method.

   @param[in] enabled Unused.
*/
static void memkey_init(int enabled){
	(void)enabled;

}
#endif

/**
   Replacement of calloc() that records the allocation when memory accounting
   (MAOS_MEM_DEBUG) is enabled. Calls error() if allocation fails.

   @param[in] nelem Number of elements.
   @param[in] nbyte Size of each element in bytes.
   @return Newly allocated zeroed memory; the caller frees it with free_maos().
*/
void *calloc_maos(size_t nelem, size_t nbyte){
	void *p=calloc_default(nelem, nbyte);
	if(!p){
		error("calloc for %ld bytes failed (%d): %s\n", nbyte*nelem, errno, strerror(errno));
	}
	if(memkey_len){
		memkey_add(p, nbyte*nelem);
	}
	if(MEM_VERBOSE){
		info("%p %s calloc with %zux%zu bytes\n", p, funtrace, nelem, nbyte);
	}
	funtrace_unset;
	return p;
}
/**
   Replacement of malloc() that records the allocation when memory accounting
   is enabled. Calls error() if allocation fails.

   @param[in] size Number of bytes.
   @return Newly allocated memory; the caller frees it with free_maos().
*/
void *malloc_maos(size_t size){
	void *p=malloc_default(size);
	if(!p){
		error("malloc for %ld bytes failed (%d): %s\n", size, errno, strerror(errno));
	}
	if(memkey_len){
		memkey_add(p, size);
	}
	if(MEM_VERBOSE){
		info("%p %s malloc with %zu bytes\n", p, funtrace, size);
	}
	funtrace_unset;
	return p;
}
/**
   Replacement of realloc() that updates the memory accounting record. Calls
   error() if allocation fails for nonzero size.

   @param[in,out] p0 Memory to reallocate, may be NULL. Invalid after the call if reallocated.
   @param[in] size New size in bytes.
   @return Reallocated memory; the caller frees it with free_maos().
*/
void *realloc_maos(void *p0, size_t size){
	//to avoid race condition if p0 and p is different and p0 is allocated to another thread
	//We delete p0 first and then readd p.
	if(!size){//realloc(p, 0) is implementation defined (and undefined in C23).
		free_maos(p0);
		funtrace_unset;
		return NULL;
	}
	if(memkey_len&&p0){
		memkey_del(p0);
	}
	void *p=realloc_default(p0, size);
	if(size){
		if(!p){
			error("realloc for %ld bytes failed (%d): %s\n", size, errno, strerror(errno));
		}
		if(memkey_len){
			memkey_add(p, size);
		}
		}
	if(MEM_VERBOSE){
		info("%p %s realloc with %zu bytes\n", p, funtrace, size);
	}
	funtrace_unset;
	return p;
}
/**
   Reallocate p0 from oldsize to newsize bytes and zero out the newly
   allocated segment.

   @param[in,out] p0 Memory to reallocate, may be NULL. Invalid after the call if reallocated.
   @param[in] oldsize Old size in bytes.
   @param[in] newsize New size in bytes.
   @return Reallocated memory; the caller frees it with free_maos().
*/
void *recalloc_maos(void *p0, size_t oldsize, size_t newsize){//zero out newly allocated segment
	void* pnew=realloc_maos(p0, newsize);
	if(newsize>oldsize){
		memset((char*)pnew+oldsize, 0, newsize-oldsize);
	}
	return pnew;
}
/**
   Replacement of free() that removes the memory accounting record.

   @param[in] p Memory to free, may be NULL.
*/
void free_maos(void *p){
	if(!p) return;
	size_t size=0;
	if(memkey_len && p){
		size=memkey_del(p);//calls free_default when marked success.
	}
	free_default(p);//must be after memkey_del to avoid race condition (add before del)
	if(MEM_VERBOSE){
		info("%p %s freed with %zu bytes.\n", p, funtrace, size);
	}
	funtrace_unset;
}

/**
   Read environment variables MAOS_MEM_DEBUG, MAOS_MEM_VERBOSE,
   MAOS_MEM_FUNTRACE, and MAOS_LOG_LEVEL.
*/
void read_sys_env(){
	READ_ENV_INT(MEM_DEBUG, 0, 2);//enable memory accounting. 1: with call location; 2: address only
	READ_ENV_INT(MEM_VERBOSE, 0, 2);//enable verbose memory operation
	READ_ENV_INT(MEM_FUNTRACE, 0, 1);//enable use funtrace instead of backtrace
	READ_ENV_INT(LOG_LEVEL, -5, 5);
}

/**
   Resolve the default memory functions, read environment variables, and
   initialize process info and memory accounting. Only runs once.
*/
static void init_mem(){
	if(!calloc_default){
		calloc_default=(void *(*)(size_t, size_t))dlsym(RTLD_DEFAULT, "calloc");
		malloc_default=(void *(*)(size_t))dlsym(RTLD_DEFAULT, "malloc");
		realloc_default=(void *(*)(void *, size_t))dlsym(RTLD_DEFAULT, "realloc");
		free_default=(void(*)(void *))dlsym(RTLD_DEFAULT, "free");
		read_sys_env();
		memkey_init(MEM_DEBUG);
		void init_process(void);
		init_process();//after memkey_init, so that free_process() frees recorded memory
		init_hosts();
		//fpconsole=fdopen(dup(fileno(stdout)), "a");
	}
}
/**
   Library constructor that calls init_mem().
*/
static __attribute__((constructor)) void init(){
	init_mem();
}
/**
   register an external set of malloc functions

   @param[in] ex_malloc Replacement for malloc. Ignored if NULL.
   @param[in] ex_calloc Replacement for calloc. Ignored if NULL.
   @param[in] ex_realloc Replacement for realloc. Ignored if NULL.
   @param[in] ex_free Replacement for free. Ignored if NULL.
*/
void register_malloc(void* (*ex_malloc)(size_t), void* (*ex_calloc)(size_t, size_t), void* (*ex_realloc)(void *, size_t), void(*ex_free)(void *)){
	if(ex_malloc)  malloc_default= ex_malloc;
	if(ex_calloc)  calloc_default= ex_calloc;
	if(ex_realloc) realloc_default=ex_realloc;
	if(ex_free)    free_default=   ex_free;
}
typedef struct deinit_t{/*contains either fun or data that need to be freed. */
	void (*fun)(void);
	void *data;
	struct deinit_t *next;
}deinit_t;
deinit_t *deinit_head=NULL;

/**
   Library destructor. Removes old cache files, calls and frees the routines
   registered by register_deinit(), and prints memory debug information if
   enabled.
*/
static __attribute__((destructor)) void deinit(){
	void freepath();
	void thread_pool_destroy();
	thread_pool_destroy();
	//remove old cache files 
	remove_file_older(DIRCACHE, -1, 30*24*3600);//1 month
	remove_file_older(DIRLOCK, -1, 30*24*3600);//1 month
	freepath();
	free_hosts();
	for(deinit_t *p1=deinit_head;p1;p1=deinit_head){
		deinit_head=p1->next;
		if(p1->fun) p1->fun();
		if(p1->data) myfree(p1->data);
		free_default(p1);
	}
	free_process();//does not free TEMP
	if(MEM_DEBUG){
		print_mem_debug();
	}
	if(fplog) fclose(fplog);
}

/**
   Register a function or data to call or free upon exit. Duplicates are ignored.

   @param[in] fun Function to call upon exit. May be NULL.
   @param[in] data Data to free upon exit. May be NULL.
*/
void register_deinit(void (*fun)(void), void *data){
	LOCK(mutex_deinit);
	init_mem();//make sure it is called as this may be called before init()
	deinit_t *node=NULL;
	for(node=deinit_head; node; node=node->next){
		if(fun&&fun==node->fun){
			fun=NULL;
		}
		if(data&&data==node->data){
			data=NULL;
		}
	}
	if(fun||data){
		node=(deinit_t *)calloc_default(1, sizeof(deinit_t));
		node->fun=fun;
		node->data=data;

		node->next=deinit_head;
		deinit_head=node;
	}
	UNLOCK(mutex_deinit);
}

static int (*signal_handler)(int)=0;//If set will be called by default_signal_handler to avoid exit.
static int error_cancelable=0;//1: signal_handler may cancel error() (register_error_handler()), e.g., in Python or MATLAB.
static volatile sig_atomic_t fatal_error_in_progress=0;
static void signal_quit_do(int sig, int pid, void *addr, int handler_called);
/**
   Signal handler installed by register_signal_handler() and
   register_error_handler(). SIGUSR1 enables memory debugging. SIGUSR2, raised
   by error(), is canceled if the handler registered by register_error_handler()
   returns nonzero (in Python or MATLAB). Otherwise the program quits: prints a
   backtrace (except SIGINT), calls the registered handler (which cleans up),
   and propagates the signal to the default handler. A second signal during the
   cleanup, or an alarm 10 seconds later (the cleanup may deadlock as it is not
   async-signal-safe), quits at once.

   @param[in] sig Signal number.
   @param[in] siginfo Signal information. May be NULL.
   @param[in] unused Unused.
*/
void default_signal_handler(int sig, siginfo_t *siginfo, void *unused){
	(void)unused;
	if(sig==0){
		dbg_time("Signal 0 caught. do nothing\n");
		return;
	}else if(sig==SIGUSR1){//Use SIGUSR1 to enable MEM_DEBUG and print memory infromation
		memkey_init(1);
		return;
	}
	int handler_called=0;
	if(sig==SIGUSR2&&error_cancelable&&signal_handler){
		/*error() that the handler may cancel. Not under fatal_error_in_progress:
		  the handler may not return (mexErrMsgTxt() jumps to MATLAB), and
		  several threads may call error() at once.*/
		info("\nSignal caught: %s (%d)\n", strsignal(sig), sig);
		print_backtrace();
		if(signal_handler(sig)){
			dbg_time("Cancel action\n");
			fflush(stdout);
			fflush(stderr);
			return;
		}
		handler_called=1;
	}
	signal_quit_do(sig, siginfo?siginfo->si_pid:0, siginfo&&iscrash(sig)?siginfo->si_addr:NULL, handler_called);
}
/**
   Quit by a signal: prints it (and a backtrace except for SIGINT), calls the
   handler of register_signal_handler() (which cleans up), and propagates the
   signal to the default handler. See default_signal_handler().

   @param[in] sig Signal number.
   @param[in] pid Process that sent the signal (SIGTERM), or 0.
   @param[in] addr Memory location of a crash, or NULL.
   @param[in] handler_called Whether the handler was already called.
*/
static void signal_quit_do(int sig, int pid, void *addr, int handler_called){
	if(__atomic_exchange_n(&fatal_error_in_progress, 1, __ATOMIC_SEQ_CST)){
		info("Signal handler is already in progress. Force quit without cleanup.\n");
		_exit(143);
	}
	signal_caught=sig;
	//The cleanup by signal_handler is not async-signal-safe and may deadlock (e.g., on a lock held by the interrupted code): quit after 10 seconds.
	struct itimerval timer={{10,0},{10,0}};
	if(setitimer(ITIMER_REAL, &timer, NULL)){
		warning("Setitimer failed\n");
	}
	if(!handler_called){
		info("\nSignal caught: %s (%d)\n", strsignal(sig), sig);
		if(sig==SIGTERM && pid){
			char sender[PATH_MAX]={0};
			get_job_progname(sender, PATH_MAX, pid);
			info("Sent by %d (%s).\n", pid, sender);
		}
		if(addr){
			info("Memory location: %p\n", addr);
		}
		if(sig!=SIGINT){
			print_backtrace();
		}
		if(signal_handler){
			dbg_time("Call signal_handler %p\n", signal_handler);
			if(signal_handler(sig)&&sig==SIGUSR2){//cancel error() (e.g., in the unit tests)
				dbg_time("Cancel action\n");
				struct itimerval notimer={{0,0},{0,0}};
				setitimer(ITIMER_REAL, &notimer, NULL);//cancel the alarm
				fflush(stdout);
				fflush(stderr);
				__atomic_store_n(&fatal_error_in_progress, 0, __ATOMIC_SEQ_CST);
				return;
			}
		}
	}
	dbg_time("Propagate signal\n");//to the default handler, which quits
	fflush(stdout);
	fflush(stderr);
	struct sigaction act={0};
	act.sa_handler=SIG_DFL;
	sigaction(sig, &act, 0);
	raise(sig);
}
/**
   A signal handler for register_signal_handler() that prints the signal and
   returns 1 so that error() (SIGUSR2) does not quit.

   @param[in] sig Signal number.
   @return 1 to cancel the default action.
*/
int dummy_signal_handler(int sig){
	info2("Signal %d caught, will %s quit.\n", sig, sig==SIGUSR2?"not":"");
	return 1;
}
/**
   Install default_signal_handler() only for SIGUSR2, which error() raises, for a
   library loaded into another program (aolib.so in Python). The program keeps
   its own handling of the crash and termination signals (e.g., Python's
   KeyboardInterrupt for SIGINT and faulthandler for SIGSEGV), which
   register_signal_handler() would replace with one that quits.

   @param[in] func Signal handler to call for SIGUSR2. Returning nonzero (or not
   returning) cancels the exit caused by error(). It also replaces the handler
   of register_signal_handler() if both are used (mex).
*/
void register_error_handler(int (*func)(int)){
	struct sigaction act={0};
	act.sa_sigaction=default_signal_handler;
	act.sa_flags=SA_SIGINFO;
	sigaction(SIGUSR2, &act, 0);
	signal_handler=func;
	error_cancelable=1;
}
/**
   Install default_signal_handler() for common fatal and termination signals.
   func, if not NULL, is called by it with the signal number to clean up before
   quitting; returning nonzero for SIGUSR2 cancels the exit caused by error().
   Use register_error_handler() instead for a func that may not return (mex),
   or when error() may be raised by several threads at once.

   @param[in] func Signal handler to call. May be NULL.
*/

void register_signal_handler(int (*func)(int)){
	//info2("Register signal handler %p\n", func);
	struct sigaction act={0};
	act.sa_sigaction=default_signal_handler;
	act.sa_flags=SA_SIGINFO;//SA_RESETHAND resets the handler to default after one shot. do not enable it to avoid crash in python or matlab or cmocka
	sigaction(SIGBUS, &act, 0);
	sigaction(SIGILL, &act, 0);
	sigaction(SIGSEGV, &act, 0);
	sigaction(SIGTRAP, &act, 0);
	sigaction(SIGINT, &act, 0);
	sigaction(SIGALRM, &act, 0);
	sigaction(SIGTERM, &act, 0);
	sigaction(SIGABRT, &act, 0);
	//sigaction(SIGHUP, &act, 0);
	signal(SIGHUP, SIG_IGN);//ignore the signal.
	sigaction(SIGUSR1, &act, 0);
	sigaction(SIGUSR2, &act, 0);
	sigaction(SIGQUIT, &act, 0);
	signal_handler=func;
	error_cancelable=0;
}
/*
  The termination signals (SIGINT, SIGTERM, SIGQUIT) handled in a thread of the
  program instead of in the thread they interrupt, where the cleanup is not
  async-signal-safe: the program blocks them with signal_quit_block() before it
  creates threads, and one thread unblocks them with signal_quit_fd() and waits
  on the descriptor; signal_quit() then quits as default_signal_handler() does.
*/
static const int quit_signals[]={SIGINT, SIGTERM, SIGQUIT};
static int quit_pipe[2]={-1, -1};
/**
   Handler of the termination signals installed by signal_quit_fd(): only
   writes the signal and its sender to the pipe (async-signal-safe).
*/
static void signal_quit_pipe(int sig, siginfo_t *siginfo, void *unused){
	(void)unused;
	const int saved=errno;
	int msg[2]={sig, siginfo?(int)siginfo->si_pid:0};
	if(write(__atomic_load_n(&quit_pipe[1], __ATOMIC_ACQUIRE), msg, sizeof(msg))!=(ssize_t)sizeof(msg)){}//full: a signal is already pending
	errno=saved;
}
/**
   Block the termination signals (SIGINT, SIGTERM, SIGQUIT) in the calling
   thread and the threads it creates afterwards. Call at the start of main().
*/
void signal_quit_block(void){
	sigset_t set;
	sigemptyset(&set);
	for(size_t i=0; i<sizeof(quit_signals)/sizeof(quit_signals[0]); i++){
		sigaddset(&set, quit_signals[i]);
	}
	pthread_sigmask(SIG_BLOCK, &set, NULL);
}
/**
   Unblock the termination signals blocked by signal_quit_block(). Call in a
   child process before exec(), which keeps the signal mask: otherwise a
   program launched by maos (e.g., the scheduler or drawdaemon) cannot be
   stopped by SIGINT, SIGTERM, or SIGQUIT.
*/
void signal_quit_unblock(void){
	sigset_t set;
	sigemptyset(&set);
	for(size_t i=0; i<sizeof(quit_signals)/sizeof(quit_signals[0]); i++){
		sigaddset(&set, quit_signals[i]);
	}
	pthread_sigmask(SIG_UNBLOCK, &set, NULL);
}
/**
   Receive the termination signals in the calling thread only: they are written
   to a pipe, whose read end is returned to poll(); read with signal_quit_read().
   Call once, from the thread that handles them, after signal_quit_block() in
   main().

   @return The read end of the pipe, or -1 on failure.
*/
int signal_quit_fd(void){
	if(quit_pipe[0]==-1){
		int fds[2];
		if(pipe(fds)){
			warning("pipe failed: %s\n", strerror(errno));
			return -1;
		}
		for(int i=0; i<2; i++){
			fcntl(fds[i], F_SETFD, FD_CLOEXEC);
		}
		fcntl(fds[1], F_SETFL, fcntl(fds[1], F_GETFL)|O_NONBLOCK);
		quit_pipe[0]=fds[0];
		__atomic_store_n(&quit_pipe[1], fds[1], __ATOMIC_RELEASE);//signal_quit_wake() may read it in another thread
		struct sigaction act={0};
		act.sa_sigaction=signal_quit_pipe;
		act.sa_flags=SA_SIGINFO|SA_RESTART;
		for(size_t i=0; i<sizeof(quit_signals)/sizeof(quit_signals[0]); i++){
			sigaction(quit_signals[i], &act, 0);
		}
	}
	sigset_t set;
	sigemptyset(&set);
	for(size_t i=0; i<sizeof(quit_signals)/sizeof(quit_signals[0]); i++){
		sigaddset(&set, quit_signals[i]);
	}
	pthread_sigmask(SIG_UNBLOCK, &set, NULL);
	return quit_pipe[0];
}
/**
   Read a signal from the descriptor of signal_quit_fd() after poll() reports
   it readable.

   @param[out] pid The process that sent it, or 0. May be NULL.
   @return The signal number, 0 for a wake up by signal_quit_wake(), or -1 on failure.
*/
int signal_quit_read(int *pid){
	int msg[2]={0, 0};
	if(read(quit_pipe[0], msg, sizeof(msg))!=(ssize_t)sizeof(msg)) return -1;
	if(pid) *pid=msg[1];
	return msg[0];
}
/**
   Wake the thread waiting on the descriptor of signal_quit_fd() (it reads 0).
*/
void signal_quit_wake(void){
	const int fd=__atomic_load_n(&quit_pipe[1], __ATOMIC_ACQUIRE);
	if(fd!=-1){
		int msg[2]={0, 0};
		if(write(fd, msg, sizeof(msg))!=(ssize_t)sizeof(msg)){}
	}
}
/**
   Quit by a termination signal from a normal thread (see signal_quit_fd()):
   cleans up with the handler of register_signal_handler() and propagates the
   signal to the default handler. Does not return, unless the handler cancels it.

   @param[in] sig Signal number.
   @param[in] pid The process that sent it, or 0.
*/
void signal_quit(int sig, int pid){
	sigset_t set;
	sigemptyset(&set);
	sigaddset(&set, sig);
	pthread_sigmask(SIG_UNBLOCK, &set, NULL);//so that raise() reaches the default handler
	signal_quit_do(sig, pid, NULL, 0);
}