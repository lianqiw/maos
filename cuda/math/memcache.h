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
#ifndef AOS_CUDA_MEMCACHE_H
#define AOS_CUDA_MEMCACHE_H
/**
   \file memcache.h
   The table of the GPU memory deduplicated by cp2gpu_dedup() (copy.h), used
   by cu_free() (runtime.h), and the lock guard lock_t.
*/
#include <map>
#include <atomic>
#include "common.h"
class lock_t{
	pthread_mutex_t& mutex;
	int enable;
public:
	/**
	   Scoped lock: lock the mutex if enabled. It is unlocked on destruction.

	   @param[in,out] _mutex Mutex to lock.
	   @param[in] _enable Whether to lock at all.
	*/
	lock_t(pthread_mutex_t& _mutex, int _enable=1):mutex(_mutex), enable(_enable){
		if(enable) LOCK(mutex);
	}
	/**
	   Unlock the mutex if it was locked.
	*/
	~lock_t(){
		if(enable) UNLOCK(mutex);
	}
};
/**
   A deduplicated GPU memory of cp2gpu_dedup().
*/
struct cumemref_t{
	unsigned int count=0;/**<Number of users*/
	uint64_t key=0;      /**<Key in cumemcache_t::memhash*/
	size_t size=0;       /**<Size in bytes, checked with the key*/
};
/**
   The table of the GPU memory deduplicated by cp2gpu_dedup(): identical data
   in the same GPU, shared by reference counting. All methods lock the table;
   those used at every free or copy skip the lock while the table is empty.
*/
class cumemcache_t{
	std::map<uint64_t, void *> memhash;/*key of the data to the memory*/
	std::map<void *, cumemref_t> memcount;/*memory to its users*/
	pthread_mutex_t mutex;
	std::atomic<long> nentry;/*number of entries in memcount*/
public:
	long nsave=0;/**<Bytes not copied thanks to deduplication*/
	/**Initialize the mutex.*/
	cumemcache_t():nentry(0){
		pthread_mutex_init(&mutex, 0);
	}
	/**
	   Find the memory registered with key and size, and count one more user.

	   @param[in,out] key Key of the data. Set to 0 if the registered memory is
	   invalid, so that the new copy is not registered under it.
	   @param[in] size Size of the GPU memory in bytes.
	   @param[in] nbyte Size of the source data in bytes, for nsave.
	   @return The memory, or NULL if not found.
	*/
	void* find(uint64_t& key, size_t size, size_t nbyte){
		lock_t tmp(mutex);
		std::map<uint64_t, void *>::iterator ih=memhash.find(key);
		if(ih==memhash.end()) return NULL;
		std::map<void*, cumemref_t>::iterator it=memcount.find(ih->second);
		if(it!=memcount.end()&&it->second.count>0&&it->second.size==size){
			it->second.count++;
			nsave+=nbyte;
			return ih->second;
		}
		warning("cumemcache_t: invalid deduplicated data %p (key=%lx, size %zu, want %zu). Not reused.\n",
			ih->second, (unsigned long)key, it!=memcount.end()?it->second.size:0, size);
		key=0;
		return NULL;
	}
	/**
	   Register new memory under key, with one user. Its data must be ready
	   for any stream (the copy completed).
	*/
	void add(void* p, uint64_t key, size_t size){
		lock_t tmp(mutex);
		memhash[key]=p;//replaces another copy of the same data made concurrently
		cumemref_t& ref=memcount[p];
		if(!ref.count) nentry++;
		ref.count=1;
		ref.key=key;
		ref.size=size;
	}
	/**
	   Drop one user of p.

	   @return 1 if p is to be freed (not registered, or no user left), else 0.
	*/
	int release(void* p){
		if(!nentry) return 1;
		lock_t tmp(mutex);
		std::map<void*, cumemref_t>::iterator it=memcount.find(p);
		if(it==memcount.end()) return 1;
		if(--it->second.count) return 0;
		std::map<uint64_t, void*>::iterator ih=memhash.find(it->second.key);
		if(ih!=memhash.end()&&ih->second==p){//the key may be of another copy
			memhash.erase(ih);
		}
		memcount.erase(it);
		nentry--;
		return 1;
	}
	/**
	   @return The number of users of p if registered, otherwise 0.
	*/
	unsigned int users(const void* p){
		if(!nentry) return 0;
		lock_t tmp(mutex);
		std::map<void*, cumemref_t>::iterator it=memcount.find((void*)p);
		return it==memcount.end()?0:it->second.count;
	}
};
extern cumemcache_t cumemcache;
/**Whether cp2gpu() deduplicates (cp2gpu_dedup()): set by gpu_dedup(), on during the setup of maos.*/
extern int cu_dedup;
#endif
