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
#include "cudata.h"
int nstream=0;
#define MEM_RESERVE 50000000 
/**Actual number of GPUs being used.*/
int NGPU=0;
int MAXGPU=0;
Array<int> GPUS;
/**for all GPU. use pointer array to avoid misuse.*/
cudata_t** cudata_all=NULL;
/**global data*/
cuglobal_t* cuglobal=NULL;
#ifdef __APPLE__
pthread_key_t cudata_key;
#else
/**for current thread and current GPU*/
__thread cudata_t* cudata=NULL;
#endif
/**
   Library constructor. Creates the pthread key for cudata on macOS.
*/
static __attribute((constructor)) void init(){
#ifdef __APPLE__
	pthread_key_create(&cudata_key, NULL);
#endif
}

/**
   Print properties (name, memory, registers, warp size) of GPU 0.
*/
void gpu_dbg(){
	cu_device_t prop;
	if(cu_device_query(0, &prop)) return;
	size_t fr=0, tot=0;
	cu_mem_info(&fr, &tot);
	dbg("name=%s\n"
		"TotalGlobalMem=%ld\n"
		"SharedMemPerBlock=%d\n"
		"regsPerBlock=%d\n"
		"warpSize=%d",
		prop.name,
		(long)tot,
		(int)prop.shared_per_block,
		prop.regs_per_block,
		prop.warp_size);
}
/**
   Return the index of the current GPU, from cudata if set, otherwise from CUDA.

   @return nvidia-smi index of the current GPU if cudata is set, otherwise the CUDA device index.
*/
int current_gpu(){
	int igpu;
	if(cudata){
		igpu=cudata->igpu;
	}else{
		igpu=cu_device();
	}
	return igpu;
}
/**
   Print memory used in the current GPU, labeled by msg. Synchronizes the device.

   @param[in] msg Label to print.
*/
void gpu_print_mem(const char* msg){
	size_t fr, tot;
	cu_sync_device();
	DO(cu_mem_info(&fr, &tot));
	dbg("GPU %d: mem used %ld MB (%s)\n", current_gpu(), (long)(tot-fr)/1024/1024, msg);
}
/**
   Return free memory of the current GPU in bytes.

   @return Free memory in bytes.
*/
long gpu_get_free_mem(void){
	size_t fr, tot;
	DO(cu_mem_info(&fr, &tot));
	return (long)fr;
}
/**
   Get the used memory/total memory ratio of a GPU and print its properties.
   The current device is changed to igpu.

   @param[in] igpu CUDA device index.
   @param[in] minimum Minimum free memory (bytes) required to use the GPU.
   @return Used memory percentage (0-100). 100 if free memory is less than
   minimum or querying the GPU fails.
*/
static long gpu_get_usage_percentage(int igpu, long minimum){
	size_t fr=0, tot=0;
	cu_device_t prop;
	int ans;
	if((ans=cu_set_device(igpu))){
		info("GPU%2d setting the device failed with error %d: %s\n", igpu, ans, cu_error_string(ans));
		return 100;
	}else if((ans=cu_mem_info(&fr, &tot))){
		info("GPU%2d getting the memory failed with error %d: %s\n", igpu, ans, cu_error_string(ans));
		return 100;
	}else if((ans=cu_device_query(igpu, &prop))){
		info("GPU%2d getting the properties failed with error %d: %s\n", igpu, ans, cu_error_string(ans));
		return 100;
	}else{
		int pageableMemoryAccess=prop.pageable;
		int concurrentManagedAccess=prop.concurrent_managed;
		int managedMemory=prop.managed;
		int unifiedAddressing=prop.unified;
		long usage=100;
		if((long)fr>minimum){
			usage=(long)((tot-fr)*100./tot);
		} 
		info("GPU%2d is %s with arch %d.%d (%d%d%d%d), %.1fGB free, %.1fGB total device memory. Usage=%ld%%\n", igpu, prop.name, prop.major, prop.minor, 
			pageableMemoryAccess, concurrentManagedAccess, managedMemory, unifiedAddressing, fr*9.3e-10, tot*9.3e-10, usage);
		/*if(0){
			dbg("PageableMemoryAccess=%d, concurrentManagedAccess=%d, managedMemory=%d, unifiedAddressing=%d\n",
				prop.pageableMemoryAccess, prop.concurrentManagedAccess, prop.managedMemory, prop.unifiedAddressing);
			if(prop.pageableMemoryAccessUsesHostPageTables){
				dbg("hostNativeAtomicSupported=%d pageableMemoryAccessUsesHostPageTables=%d directManagedMemAccessFromHost=%d\n",
					prop.hostNativeAtomicSupported, prop.pageableMemoryAccessUsesHostPageTables, prop.directManagedMemAccessFromHost);
			}
		}*/
		/* About unified memory. There are three levels of support depending the cuda device capability.
			Level 1: Capability<6 supports mangedMemory=1 but with concurrentManagedAccess=0. There are the following limitations:
				1. Default visibility of cudaMallocManaged memory is with all GPUs. CPU cannot access it (segfault otherwise) while any kernel is not synchronized. 
					When any kernel launches, all managed memory are migrated to the GPU.
				2. call cudaMallocManaged initially with CPU visibility and then attach memory to a single stream. CPU can access after the stream is synchronized. 
					When a kernel launches, only global and attached managed memory are migrated to the GPU.
				3. After device or stream synchronization, when CPU accesses unified memory, entire allocation or attached regions are migrated to CPU (not page level).

			Level 2: Managed memory with full support. Has concurrentManagedAccess=1. However, only cudaMallocManaged memory allow unified access.
				GPUs with Capability >=6 introduces page faulting mechanism that automatically migrates pages between CPU and GPU and between GPUs. 
				Migration is page-granular and demand-driven. Page access triggers page migration. 
				
				*Explicit Device or Stream Synchronization is still needed for data coherency.*

			Level 3: Full unified memory support.  All memory is unified memory.
			GPUs with Capability>=7.5 on Linux with HMM, and Nvidia open kernel module>=535 also have pageableMemoryAccess=1. 
				There are two types for cache coherency:
				1. Hardware coherent systems (NVIDIA Grace Hopper) offer a logically combined page table for both CPU and GPUs. 
					They offer cache-line level coherence. No page fault is needed for concurrent access. 
					Only available on systems that have shared physical memory between CPU and GPU 
				2. Software coherent systems uses separate logical page tables and uses page fault and migration to allow concurrent access. 
					In this case, avoid frequent inter-leaved access to reduce page faulting. 
					
				*Explicit Device or Stream Synchronization is still needed for data coherency.*

			To improve the performance, data prefetching and data usage hints maybe helpful.
		*/
		return usage;
	}
}
/*static int cmp_long_ascend(const long *a, const long *b){
	if(*b<*a){
		return 1;
	} else if(*a<*b){
		return -1;
	} else{
		return 0;
	}
}*/
/**
   qsort comparator to sort by the second element in ascending order.

   @param[in] pa First row of the gpu_info array.
   @param[in] pb Second row of the gpu_info array.
   @return 1 if a[1]>b[1], -1 if a[1]<b[1], 0 otherwise.
*/
static int cmp_long2_ascend(const void *pa, const void *pb){
	const long *a=(const long *)pa;
	const long *b=(const long *)pb;
	if(a[1]>b[1]){
		return 1;
	} else if(a[1]<b[1]){
		return -1;
	} else{
		return 0;
	}
}
/**
   qsort comparator to sort by the third element in ascending order.

   @param[in] pa First row of the gpu_info array.
   @param[in] pb Second row of the gpu_info array.
   @return 1 if a[2]>b[2], -1 if a[2]<b[2], 0 otherwise.
*/
static int cmp_long3_ascend(const void *pa, const void *pb){
	const long *a=(const long *)pa;
	const long *b=(const long *)pb;
	if(a[2]>b[2]){
		return 1;
	} else if(a[2]<b[2]){
		return -1;
	} else{
		return 0;
	}
}
struct task_t{
	float timing;/*based on empirical data*/
	int* dest;
	char name[64];
};
/**
   qsort comparator to sort tasks by timing in descending order.

   @param[in] pa First task.
   @param[in] pb Second task.
   @return 1 if b is slower, -1 if b is faster, 0 if equal.
*/
static int task_cmp(const void *pa, const void *pb){
	const task_t *a=(const task_t *)pa;
	const task_t *b=(const task_t *)pb;
	if(b->timing>a->timing){
		return 1;
	} else if(b->timing<a->timing){
		return -1;
	} else{
		return 0;
	}
}
/**
   Check that the CUDA driver is not older than the CUDA runtime. Errors out if
   it is.

   @return 1 if the driver is older (if error() returns), otherwise 0.
*/
int check_cuda_version(){
	int driverVersion = 0;
	int runtimeVersion = 0;

	if(cu_driver_too_old(&driverVersion, &runtimeVersion)){
		error("CUDA Driver version %d is older than CUDA Runtime version %d. Please update your GPU driver.\n", driverVersion, runtimeVersion);
		return 1;
	}
	return 0;
}
/**
   Initialize GPU: select GPUs, allocate per GPU data, and assign
   reconstruction, evaluation and WFS tasks to GPUs based on empirical timing.

   when mix Tesla and GTX cards, the ordering the GPUs may be different in CUDA
   and NVML, causing the selection of GPUs to fail. Do not use NVML

   @param[in] parms Simulation parameters used to estimate memory requirement
   and assign tasks. May be NULL.
   @param[in,out] gpus If not NULL, it is of length ngpu and specifies the GPU
   indices (nvidia-smi order) to use. A negative entry disables all previous
   entries. Deduplicated in place.
   @param[in] ngpu If gpus is NULL, number of GPUs to use, all if 0. Negative
   disables GPU.
   @param[in] required The GPUs are required (-g or -G): it is an error if
   none can be used or a GPU of gpus does not exist or cannot be used, and a
   warning if fewer than ngpu are found.
   @return Number of GPUs used (NGPU). 0 if GPU is not available or not needed.
*/
int gpu_init(const parms_t* parms, int* gpus, int ngpu, int required){
	//Set the CUDA CACHE size big enough if user didn't set it.
	setenv("CUDA_CACHE_MAXSIZE", "1000000000", 0);

	MAXGPU=cu_device_count();
	if(MAXGPU==0){//no GPUs available.
		if(required){
			error("GPU is requested (-g or -G) but no GPU is available.\n");
		}
		info2("No GPUs available.\n");
		return 0;
	}
	const int ngpu_req=gpus?0:ngpu;//number of GPUs requested by -G
	if(gpus && !ngpu){
		warning("gpus is set, but ngpu=0. set gpus to NULL.\n");
		gpus=NULL;
	}
	check_cuda_version();
	
	if(gpus){//user prescribed list of GPUs
		int ngpu2=0;
		for(int ig=0; ig<ngpu; ig++){
			//info("gpus[%d]=%d, ngpu=%d, ngpu2=%d\n", ig, gpus[ig], ngpu, ngpu2);
			if(gpus[ig]<0){
				ngpu2=0;//-1 disable all previous entry
			}else{
				int found=0;//check for duplicate entry. Skip if found.
				for(int jg=0; jg<ngpu2; jg++){
					if(gpus[jg]==gpus[ig]){
						found=1;
						break;
					}
				}
				if(!found){
					gpus[ngpu2]=gpus[ig];
					ngpu2++;
				}
			}
		}
		if(ngpu2==0){
			ngpu=-1;
		}else{
			ngpu=ngpu2;
		}
	}
	if(ngpu<0){
		info("CUDA is disabled by user.\n");
		NGPU=0;
		return 0;
	}
	long mem_minimum=0;
	if(parms){
		if(parms->gpu.evl||parms->gpu.wfs){
			const int nps=parms->atm.nps;
			long nxn=parms->atm.nxnmax;
			mem_minimum+=sizeof(Real)*nps*nxn*nxn;
		}
		if(parms->gpu.evl){
			mem_minimum+=sizeof(Real)*parms->evl.nevl*(long)pow(parms->aper.d/parms->evl.dx, 2);
		}
		if(parms->gpu.wfs&&!parms->sim.idealtomo){
			for(int ipowfs=0; ipowfs<parms->npowfs; ipowfs++){
				mem_minimum+=sizeof(Real)*parms->powfs[ipowfs].nwfs*(long)pow(parms->aper.d/parms->powfs[ipowfs].dx, 2)*2;
			}
		}
		if(parms->gpu.tomo||parms->gpu.fit){
			mem_minimum+=sizeof(Real)*parms->atmr.nps*(long)pow(parms->aper.d*parms->tomo.pos/parms->atmr.dx, 2)*2;
		}
		//mem_minimum*=2;
		if(mem_minimum==0){//gpu is disabled
			return 0;
		} else{
			dbg("CUDA: minimum memory requirement is %.1fGB\n", mem_minimum/(real)(1024*1024*1024));
		}
	} else{
		mem_minimum=1000000000;//1GB.
	}
	char fnlock[PATH_MAX];
	snprintf(fnlock, PATH_MAX, "%s/gpu.lock", TEMP);
	int fdlock=lock_file(fnlock, 1);
	/*
	  Create a mapping between CUDA device ordering and NVML ordering (nvidia-smi).
	  [0] is CUDA index
	  [1] is PCI bus id. = INT_MAX if disabled
	  [2] is memory usage ratio percentage (100 is full)
	*/
	NumArray<long>gpu_info(4, MAXGPU);//cuda index, and nvidia-smi index, and memory usage
	int gpu_valid_count=0;
	for(int ic=0; ic<MAXGPU; ic++){
		cu_device_t properties;
		gpu_info(0,ic)=ic;//cuda-index
		gpu_info(1,ic)=0;//nvidia-smi reported index (order of pci bus id)
		gpu_info(2,ic)=100;//preset to 100%
		gpu_info(3,ic)=0;//flag 0: unknown or not usable or disabled, 1: usable. 2: being used.
		if(!cu_set_device(ic) &&!cu_device_query(ic, &properties)){
			gpu_info(1,ic)=properties.pci_bus;//nvidia-smi order (pci index)
			gpu_info(3,ic)=1;//mark usable
			gpu_valid_count++;
		}else{
			warning("Error getting information for CUDA GPU %d, skip.\n", ic);
		}
	}
	if(!gpu_valid_count){
		goto end;
	}
	//sort to obtain [1] as nvidia-smi index
	qsort(gpu_info, MAXGPU, gpu_info.Nx()*sizeof(long), cmp_long2_ascend);
	//check whether GPU is disabled by environment variable
	for(int ig=0; ig<MAXGPU; ig++){
		gpu_info(1,ig)=ig;//PCI-id ordering. (nvidia-smi order)
		if(gpu_info(3,ig)){
			char tmp[64];
			snprintf(tmp, sizeof(tmp), "MAOS_GPU_DISABLE_%d", ig);
			const char *ctmp=NULL;
			if((ctmp=getenv(tmp))&&ctmp[0]!='0'){
				info("GPU %d is disabled by environment variable %s=%s\n", ig, tmp, ctmp);
				gpu_info(3,ig)=0;
			}
		}
	}
	//gmap[igpu] is sorted by PCI bus id (nvidia-smi index)
	NGPU=0;
	if(ngpu==0||ngpu>MAXGPU){
		ngpu=MAXGPU;
	}
	GPUS.init(ngpu, 2); //stores CUDA index
	if(gpus){
		/*
		  	User specified exact GPUs using PCI bus index to use. We check every
	  		entry. If <0 is found, do not use any GPU. If >=MAXGPU is found,
	  		skip the GPU and print warning. If duplicates are found, use only
	  		once.              
	 	*/
		//sort by nvidia-smi (pcie) order
		
		for(int ii=0; ii<ngpu; ii++){
			int ig=gpus[ii];//user uses nvidia-smi ordering
			if(ig>=MAXGPU){
				error("GPU %d is requested (-g) but does not exist: %d GPUs are available.\n", ig, MAXGPU);
			}else if(gpu_info(3,ig)==0){
				error("GPU %d is requested (-g) but is not usable.\n", ig);
			} else{
				GPUS(NGPU, 0)=gpu_info(0,ig);
				GPUS(NGPU, 1)=gpu_info(1,ig);
				gpu_info(3,ig)=2;//mark used.
				NGPU++;
			}
		}
	} else{//Sort and use least busy GPUs.
		for(int ig=0; ig<MAXGPU; ig++){
			int ic=gpu_info(0,ig);//cuda index
			if(gpu_info(3,ig)){
				gpu_info(2,ig)=gpu_get_usage_percentage(ic, mem_minimum);
			}
		}
		/*sort so that gpus with more available memory is in the front.*/
		qsort(gpu_info, MAXGPU, gpu_info.Nx()*sizeof(long), cmp_long3_ascend);
		for(int ig=0; ig<ngpu; ig++){
			if(gpu_info(3,ig) && gpu_info(2,ig)<100){
				GPUS(NGPU,0)=(int)gpu_info(0,ig);//cuda index
				GPUS(NGPU,1)=(int)gpu_info(1,ig);//nvidia-smi index
				gpu_info(3,ig)=2;//mark used
				NGPU++;
			}
		}
	}
	for(int ig=0; ig<MAXGPU; ig++){
		if(gpu_info(3,ig)==1){
			dbg("GPU %ld is not used; reset its context.\n", gpu_info(1,ig));
			cu_set_device(gpu_info(0,ig));
			cu_device_reset();//releases context, frees memory.
		}
	}
	if(required&&!NGPU){
		error("GPU is requested (-g or -G) but none can be used (busy or without enough memory).\n");
	}else if(required&&ngpu_req>0&&NGPU<ngpu_req){
		warning("%d GPUs are requested (-G) but only %d can be used.\n", ngpu_req, NGPU);
	}
	if(NGPU){
		cuglobal=new cuglobal_t;
		cudata_all=new cudata_t*[NGPU];

		info2("Using GPU");
		for(int i=0; i<NGPU; i++){
			//cudaInitDevice(GPUS(i, 0), 0, 0);//Does not seem to be necessary. cudaSetDevice does the same thing and more.
			cu_set_device(GPUS(i,0));
			cudata_all[i]=new cudata_t;//make sure allocation on the right gpu.
			gpu_set(i);//set cudata
			cudata->igpu=GPUS(i,1);//nvidia-smi index
			info2(" %d", GPUS(i,1));//cudata->igpu);
			//Reserve memory in GPU so the next maos will not pick this GPU.
			cudata->reserve.init(MEM_RESERVE, 1);
		}
		info2("\n");
		/*for(int i=0; i<NGPU; i++){
			gpu_set(i);
			for(int j=0; j<NGPU; j++){
				if(j!=i){
					int peer;
					DO(cudaDeviceCanAccessPeer(&peer, i, j));
					if(peer){
						DO(cudaDeviceEnablePeerAccess(j, 0));
						if(i==0) dbg2("Enable peer to peer access\n");
					} else{
						if(i==0) dbg2("Does not support peer to peer access\n");
						//Peer to peer access is not supported in Geforce RTX cards.
					}
				}
			}
		}*/
		gpu_ext_enable(1);
		if(parms){
			/*Assign task to gpu evenly based on empirical data to maximum GPU
			 * usage. We first gather together all the tasks and assign a timing
			 * in ms to each. Sort all the tasks in descend order and then
			 * iteratively assign each task to the minimally used GPU*/
			cuglobal->evlgpu.init(parms->evl.nevl, 1);
			cuglobal->wfsgpu.init(parms->nwfs, 1);
			int ntask=0;
			if(parms->gpu.tomo||parms->gpu.fit||parms->gpu.lsr) ntask++;
			if(parms->gpu.evl) ntask+=parms->evl.nevl;
			if(parms->gpu.wfs) ntask+=parms->nwfs;
			if(ntask==0){
				info("GPU is not needed\n");
				for(int ig=0; ig<NGPU; ig++){
					gpu_set(ig);
					delete cudata;
				}
				delete[] cudata_all; cudata_all=NULL;
				delete cuglobal; cuglobal=NULL;
				NGPU=0;
				GPUS.deinit();
				goto end;
			}
			struct task_t* tasks=(task_t*)calloc(ntask, sizeof(task_t));
			//recon
			int count=0;
			if(parms->gpu.tomo||parms->gpu.fit||parms->gpu.lsr){
				tasks[count].timing=20;//ms
				tasks[count].dest=&cuglobal->recongpu;
				snprintf(tasks[count].name, 64, "RECON");
				count++;
			}
			//evl
			for(int ievl=0; parms->gpu.evl&&ievl<parms->evl.nevl; ievl++){
				if(parms->evl.psfmean==1&&parms->evl.psf->p[ievl]){
					tasks[count].timing=100;//ms; more time for PSF
				} else{
					tasks[count].timing=10;//ms
				}
				tasks[count].dest=cuglobal->evlgpu()+ievl;
				snprintf(tasks[count].name, 64, "EVL %d", ievl);
				count++;
			}
			//wfs
			for(int iwfs=0; parms->gpu.wfs&&iwfs<parms->nwfs; iwfs++){
				const int ipowfs=parms->wfs[iwfs].powfs;
				if(parms->powfs[ipowfs].type==WFS_PY){//pwfs is slower
					tasks[count].timing=50;
				} else if(parms->powfs[ipowfs].usephy){
					tasks[count].timing=20;
				} else{
					tasks[count].timing=10;
				}
				tasks[count].dest=cuglobal->wfsgpu()+iwfs;
				snprintf(tasks[count].name, 64, "WFS %d", iwfs);
				count++;
			}
			qsort(tasks, count, sizeof(task_t), task_cmp);
			NumArray<float>timtot(NGPU);
			for(int igpu=0; igpu<NGPU; igpu++){
				timtot[igpu]=0;
			}
			for(int it=0; it<count; it++){
				int min_gpu=0; /*current gpu with minimum task*/
				float min_val=INFINITY;
				for(int igpu=0; igpu<NGPU; igpu++){
					if(timtot[igpu]<min_val){
						min_val=timtot[igpu];
						min_gpu=igpu;
					}
				}
				*(tasks[it].dest)=min_gpu;
				timtot[min_gpu]+=tasks[it].timing;
				dbg3("%s --> GPU %d\n", tasks[it].name, GPUS(*tasks[it].dest,1));
			}
			free(tasks);
			
			info("Use %d GPUs for%s%s%s%s%s\n", NGPU,
				parms->gpu.wfs?" WFS":"",
				parms->gpu.lsr?" LSR":"",
				parms->gpu.tomo?" Tomo":"",
				parms->gpu.fit?" Fit":"",
				parms->gpu.evl?" Evl":""
			);
		}
	}
end:
	close(fdlock);
	return NGPU;
}

/**
   Free per-GPU (cudata) and global (cuglobal) GPU data and reset NGPU to 0.
*/
void gpu_cleanup(void){
	if(NGPU){
		for(int ig=0; ig<NGPU; ig++){
			gpu_set(ig);
			delete cudata;
		}
		delete[] cudata_all;
		delete cuglobal;
		GPUS.deinit();
		NGPU=0;
	}
}
