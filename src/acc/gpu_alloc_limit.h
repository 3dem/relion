#ifndef ACC_GPU_ALLOC_LIMIT_H_
#define ACC_GPU_ALLOC_LIMIT_H_
// Limit the custom GPU allocator's up-front allocation on integrated (unified-memory) GPUs.
//
// RELION sizes this allocation from cudaMemGetInfo's "free device memory", which is correct on a
// discrete card: that memory belongs to the GPU and nothing else wants it. On an integrated GPU
// (NVIDIA GB10 / DGX Spark, Jetson, Grace-class iGPUs) it is the HOST's free memory, so the default
// behaviour claims most of the machine's RAM up front, leaving the OS and every other process to
// share what is left.
//
// This is worse than an ordinary over-allocation, because memory obtained through cudaMalloc on these
// devices is not visible to the kernel's OOM killer or to cgroup accounting. An over-commitment
// therefore cannot be reclaimed by killing the offending process.
//
// So on an integrated device this sizes the allocation from /proc/meminfo's MemAvailable, less a
// reserve for the OS and other processes, and caps the allocation at that figure. NVIDIA's own DGX
// Spark documentation gives the same advice -- do not rely on cudaMemGetInfo alone on unified memory,
// and use MemAvailable as the reference -- and both vLLM (PR #35356) and llama.cpp (#17537) use
// cudaDeviceProp::integrated to make the same distinction.
//
// On a discrete GPU nothing changes: the function returns its argument untouched.
//
// RELION_GPU_ALLOC_LIMIT_MB=<N> overrides the automatic figure with an explicit cap in MB, for cases
// where the operator knows better than MemAvailable does (a shared machine, a reserved budget).
// RELION_GPU_ALLOC_LIMIT_MB=0 disables the limit entirely and restores the previous behaviour.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include "src/acc/settings.h"
#ifdef _CUDA_ENABLED
#include <cuda_runtime.h>
#elif defined(_HIP_ENABLED)
#include <hip/hip_runtime.h>
#endif

// MemAvailable in bytes, or 0 if /proc/meminfo cannot be read or does not provide it.
// MemAvailable rather than MemFree: it is the kernel's own estimate of what can be had without
// swapping, it accounts for reclaimable page cache, and it is what NVIDIA's guidance refers to.
static inline size_t relionHostMemAvailableBytes()
{
	FILE *f = fopen("/proc/meminfo", "r");
	if (f == NULL)
		return 0;
	char line[256];
	size_t kb = 0;
	while (fgets(line, sizeof(line), f) != NULL)
	{
		if (strncmp(line, "MemAvailable:", 13) == 0)
		{
			if (sscanf(line + 13, "%zu", &kb) != 1)
				kb = 0;
			break;
		}
	}
	fclose(f);
	return kb * 1024;
}

// MemTotal in bytes, or 0. Used only to scale the reserve on small machines.
static inline size_t relionHostMemTotalBytes()
{
	FILE *f = fopen("/proc/meminfo", "r");
	if (f == NULL)
		return 0;
	char line[256];
	size_t kb = 0;
	while (fgets(line, sizeof(line), f) != NULL)
	{
		if (strncmp(line, "MemTotal:", 9) == 0)
		{
			if (sscanf(line + 9, "%zu", &kb) != 1)
				kb = 0;
			break;
		}
	}
	fclose(f);
	return kb * 1024;
}

static inline size_t relionCapGpuAllocation(size_t allocationSize, int device_id)
{
	// Explicit operator override, including "0" to turn the limit off.
	const char *env = getenv("RELION_GPU_ALLOC_LIMIT_MB");
	if (env != NULL && env[0] != '\0')
	{
		double mb = atof(env);
		if (mb <= 0.)
			return allocationSize;			// disabled on purpose
		size_t cap = (size_t)(mb * 1000. * 1000.);
		if (allocationSize > cap)
		{
			printf("INFO: RELION_GPU_ALLOC_LIMIT_MB caps the GPU allocation on device %d at %zu MB (was %zu MB).\n",
			       device_id, cap / 1000000, allocationSize / 1000000);
			fflush(stdout);
			allocationSize = cap;
		}
		return allocationSize;
	}

	accGPUDeviceProp prop;
	if (accGPUGetDeviceProperties(&prop, device_id) != 0 || !prop.integrated)
		return allocationSize;				// discrete GPU: unchanged

	size_t avail = relionHostMemAvailableBytes();
	if (avail == 0)
	{
		// Integrated, but we cannot see MemAvailable: warn rather than guess at a cap.
		printf("WARNING: device %d is an integrated GPU sharing system memory, and /proc/meminfo could not be read, "
		       "so RELION cannot size its allocation against host memory. It will allocate %zu MB up front. "
		       "Consider RELION_GPU_ALLOC_LIMIT_MB or --free_gpu_memory.\n",
		       device_id, allocationSize / 1000000);
		fflush(stdout);
		return allocationSize;
	}

	// Reserve for the OS and other processes: 8 GB, or 10% of RAM on a machine small enough that 8 GB
	// would be a large share of it.
	size_t total = relionHostMemTotalBytes();
	size_t reserve = (size_t)8 * 1000 * 1000 * 1000;
	if (total > 0 && total / 10 < reserve)
		reserve = total / 10;

	size_t cap = (avail > reserve) ? avail - reserve : 0;
	if (cap == 0)
	{
		printf("WARNING: device %d is an integrated GPU and host memory is nearly exhausted "
		       "(MemAvailable %zu MB, reserve %zu MB). RELION will allocate %zu MB up front and the machine may "
		       "run out of memory.\n",
		       device_id, avail / 1000000, reserve / 1000000, allocationSize / 1000000);
		fflush(stdout);
		return allocationSize;
	}

	if (allocationSize > cap)
	{
		printf("INFO: device %d is an integrated GPU sharing system memory; limiting the GPU allocation to %zu MB "
		       "(host MemAvailable %zu MB less a %zu MB reserve) instead of %zu MB. "
		       "Override with RELION_GPU_ALLOC_LIMIT_MB, or RELION_GPU_ALLOC_LIMIT_MB=0 to disable.\n",
		       device_id, cap / 1000000, avail / 1000000, reserve / 1000000, allocationSize / 1000000);
		fflush(stdout);
		allocationSize = cap;
	}
	return allocationSize;
}
#endif
