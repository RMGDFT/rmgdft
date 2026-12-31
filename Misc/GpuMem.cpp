/*
 *
 * Copyright 2020 The RMG Project Developers. See the COPYRIGHT file 
 * at the top-level directory of this distribution or in the current
 * directory.
 * 
 * This file is part of RMG. 
 * RMG is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 2 of the License, or
 * any later version.
 *
 * RMG is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
*/

/*
   Wrapper functions that simplify using various cuda, hip and sycl runtime calls.

   These functions use the same return semantics as their cuda or hip counterparts
   but for now RMG does not try to recover from an error condition so if the functions
   are not successful rmg::error is called and execution terminated so the caller
   does not need to check return codes.

*/

#include "GpuAlloc.h"
#include "rmg_error.h"
#include "transition.h"
#include "rmg_error.h"



void MallocHostOrDevice(void **ptr, size_t size)
{
    if(ct.tddft_gpu)
    {
        gpuMalloc(ptr, size);
    }
    else
    {
        *ptr = malloc(size);
    }
}
void FreeHostOrDevice(void *ptr)
{
    if(ct.tddft_gpu)
    {
        gpuFree(ptr);
    }
    else
    {
        free(ptr);
    }
}

#if HIP_ENABLED

#ifdef __HIP_PLATFORM_NVCC__
#include <cuda.h>
#include <cuda_runtime_api.h>
#endif

void gpuMalloc(void **ptr, size_t size, const std::source_location loc)
{
    rmg::error(hipMalloc(ptr, size), loc);
}

void gpuMallocManaged(void **ptr, size_t size, const std::source_location loc)
{
    rmg::error(hipMallocManaged(ptr, size), loc);
}

void gpuMallocHost(void **ptr, size_t size, const std::source_location loc)
{
    if(ct.gpu_managed_memory)
    {
        rmg::error(hipMallocManaged(ptr, size), loc);
    }
    else
    {
        rmg::error(hipMallocHost(ptr, size), loc);
    }
}

void gpuFree(void *ptr, const std::source_location loc)
{
    rmg::error(hipFree(ptr), loc);
}

void gpuFreeHost(void *ptr, const std::source_location loc)
{
    if(ct.gpu_managed_memory)
    {
        rmg::error(hipFree(ptr), loc);
    }
    else
    {
        rmg::error(hipFreeHost(ptr), loc);
    }
}

void gpuMemcpy(void *dst, const void *src, size_t sizeBytes, hipMemcpyKind kind, const std::source_location loc)
{
    rmg::error(hipMemcpy(dst, src, sizeBytes, kind), loc);
}

void gpuMemcpyAsync (void *dst, const void *src, size_t sizeBytes, hipMemcpyKind kind, hipStream_t stream, const std::source_location loc)
{
    rmg::error(hipMemcpyAsync (dst, src, sizeBytes, kind, stream), loc);
}

void gpuMemPrefetchAsync ( const void* devPtr, size_t count, int  dstDevice, hipStream_t stream, const std::source_location loc)
{
    // Bit of a hack until HIP implements this
#ifdef __HIP_PLATFORM_NVCC__
    rmg::error(cudaMemPrefetchAsync (devPtr, count, dstDevice, stream), loc);
#endif
}
void gpuStreamCreateWithFlags (hipStream_t *stream, unsigned int flags, const std::source_location loc)
{
    rmg::error(hipStreamCreateWithFlags (stream, flags), loc);
}
void gpuStreamDestroy (hipStream_t stream, const std::source_location loc)
{
    rmg::error(hipStreamDestroy (stream), loc);
}
void gpuMemcpy2D (void *dst, size_t dpitch, const void *src, size_t spitch, size_t width, size_t height, hipMemcpyKind kind, const std::source_location loc)
{
    rmg::error(hipMemcpy2D (dst, dpitch, src, spitch, width, height, kind), loc);
}
void gpuDeviceReset (const std::source_location loc)
{
    rmg::error(hipDeviceReset(), loc);
}
void gpuSetDevice (int deviceId, const std::source_location loc)
{
    rmg::error(hipSetDevice (deviceId), loc);
}
void gpuGetDevice (int *deviceId, const std::source_location loc)
{
    rmg::error(hipGetDevice (deviceId), loc);
}
void gpuSetDeviceFlags (unsigned flags, const std::source_location loc)
{
    rmg::error(hipSetDeviceFlags (flags), loc);
}
void gpuHostRegister(void *hostPtr, size_t sizeBytes, unsigned int flags, const std::source_location loc)
{
    rmg::error(hipHostRegister(hostPtr, sizeBytes, flags), loc);
}
void gpuHostUnregister(void *hostPtr, const std::source_location loc)	
{
    rmg::error(hipHostUnregister(hostPtr), loc);
}
void gpuGetDeviceCount(int *count, const std::source_location loc)
{
    rmg::error(hipGetDeviceCount(count), loc);
}
void gpuStreamSynchronize (hipStream_t stream, const std::source_location loc)
{
    rmg::error(hipStreamSynchronize (stream), loc);
}
#elif CUDA_ENABLED

void gpuMalloc(void **ptr, size_t size, const std::source_location loc)
{
    rmg::error(cudaMalloc(ptr, size), loc);
}

void gpuMallocManaged(void **ptr, size_t size, const std::source_location loc)
{
    rmg::error(cudaMallocManaged(ptr, size), loc);
}

void gpuMallocHost(void **ptr, size_t size, const std::source_location loc)
{
    if(ct.gpu_managed_memory)
    {
        gpuMallocManaged(ptr, size, loc);
    }
    else
    {
        rmg::error(cudaMallocHost(ptr, size), loc);
    }
}

void gpuFree(void *ptr, const std::source_location loc)
{
    rmg::error(cudaFree(ptr), loc);
}

void gpuFreeHost(void *ptr, const std::source_location loc)
{
    if(ct.gpu_managed_memory)
    {
        rmg::error(cudaFree(ptr), loc);
    }
    else
    {
        rmg::error(cudaFreeHost(ptr), loc);
    }
}

void gpuMemcpy(void *dst, const void *src, size_t sizeBytes, cudaMemcpyKind kind, const std::source_location loc)
{
    rmg::error(cudaMemcpy(dst, src, sizeBytes, kind), loc);
}

void gpuMemcpyAsync (void *dst, const void *src, size_t sizeBytes, cudaMemcpyKind kind, cudaStream_t stream, const std::source_location loc)
{
    rmg::error(cudaMemcpyAsync (dst, src, sizeBytes, kind, stream), loc);
}

void gpuMemPrefetchAsync ( const void* devPtr, size_t count, int _dstDevice, cudaStream_t stream, const std::source_location loc)
{
#if CUDA_VERSION_MAJOR >= 13
    struct cudaMemLocation dstDevice = {
        .type = cudaMemLocationTypeDevice,
        .id = _dstDevice,
    };
    rmg::error(cudaMemPrefetchAsync (devPtr, count, dstDevice, 0, stream), loc);
#else
    rmg::error(cudaMemPrefetchAsync (devPtr, count, _dstDevice, stream), loc);
#endif
}
void gpuStreamCreateWithFlags (cudaStream_t *stream, unsigned int flags, const std::source_location loc)
{
    rmg::error(cudaStreamCreateWithFlags (stream, flags), loc);
}
void gpuStreamDestroy (cudaStream_t stream, const std::source_location loc)
{
    rmg::error(cudaStreamDestroy (stream), loc);
}
void gpuMemcpy2D (void *dst, size_t dpitch, const void *src, size_t spitch, size_t width, size_t height, cudaMemcpyKind kind, const std::source_location loc)
{
    rmg::error(cudaMemcpy2D (dst, dpitch, src, spitch, width, height, kind), loc);
}
void gpuDeviceReset (const std::source_location loc)
{
    rmg::error(cudaDeviceReset(), loc);
}
void gpuSetDevice (int deviceId, const std::source_location loc)
{
    rmg::error(cudaSetDevice (deviceId), loc);
}
void gpuGetDevice (int *deviceId, const std::source_location loc)
{
    rmg::error(cudaGetDevice (deviceId), loc);
}
void gpuSetDeviceFlags (unsigned flags, const std::source_location loc)
{
    rmg::error(cudaSetDeviceFlags (flags), loc);
}
void gpuHostRegister(void *hostPtr, size_t sizeBytes, unsigned int flags, const std::source_location loc)
{   
    rmg::error(cudaHostRegister(hostPtr, sizeBytes, flags), loc);
}
void gpuHostUnregister(void *hostPtr, const std::source_location loc)	
{
    rmg::error(cudaHostUnregister(hostPtr), loc);
}
void gpuGetDeviceCount(int *count, const std::source_location loc)
{
    rmg::error(cudaGetDeviceCount(count), loc);
}
void gpuStreamSynchronize (cudaStream_t stream, const std::source_location loc)
{
    rmg::error(cudaStreamSynchronize (stream), loc);
}
#elif SYCL_ENABLED
#include <CL/sycl.hpp>
#include "GpuAlloc.h"
#include <omp.h>

//void FreeHostOrDevice(void *ptr)
//{
//    int device_id = omp_get_default_device();
//    omp_target_free(ptr, device_id);
//}
int gpuMalloc(void **ptr, size_t size)
{
    *ptr = cl::sycl::malloc_device(size, ct.sycl_Q);

    if(size && !*ptr)
    {
        rmg::error("Error allocating device memory. Terminating.");
        return -1;
    }
    return 0;
}

//cudaError_t gpuMallocManaged(void **ptr, size_t size)
//{
//    cudaError_t cuerr = cudaMallocManaged(ptr, size);
//    if(cuerr != cudaSuccess)
//    rmg::error("Error allocating gpu memory. Terminating.");
//    return cuerr;
//}

int gpuMallocHost(void **ptr, size_t size)
{
    *ptr = cl::sycl::malloc_host(size, ct.sycl_Q);
    if(size && !*ptr)
    {
        rmg::error("Error allocating host memory. Terminating.");
        return -1;
    }
    return 0;
}

int gpuFree(void *ptr)
{
    cl::sycl::free(ptr, ct.sycl_Q);
    return 0;
}

int gpuFreeHost(void *ptr)
{
    cl::sycl::free(ptr, ct.sycl_Q);
    return 0;
}
int gpuMemcpy(void *dst, const void *src, size_t sizeBytes, int kind)
{
    ct.sycl_Q.memcpy( dst, src, sizeBytes);
    ct.sycl_Q.wait();
    return 0;
}

// Support for gpu_sycl_runtime.h: the default stream is ct.sycl_Q, and the queues made by
// gpuStreamCreate are kept so that gpuDeviceSynchronize can wait for all of them.
#include <mutex>
#include <unordered_map>
#include <vector>
#include <cstdint>
#include <set>
namespace {
std::mutex sycl_queue_mutex;
std::set<sycl::queue *> sycl_queues;
}
sycl::queue &rmg_sycl_default_queue(void)
{
    return ct.sycl_Q;
}
void rmg_sycl_register_queue(sycl::queue *q)
{
    std::lock_guard<std::mutex> lock(sycl_queue_mutex);
    sycl_queues.insert(q);
}
void rmg_sycl_unregister_queue(sycl::queue *q)
{
    std::lock_guard<std::mutex> lock(sycl_queue_mutex);
    sycl_queues.erase(q);
}
void rmg_sycl_wait_all(void)
{
    ct.sycl_Q.wait_and_throw();
    std::lock_guard<std::mutex> lock(sycl_queue_mutex);
    for(auto q : sycl_queues) q->wait_and_throw();
}
// Device copies of large kernel arguments (gpu_sycl::to_kernel_arg). The stencil tables of the GPU
// multigrid solver change rarely, so one device copy per distinct content is kept for the whole run;
// a lookup costs a hash and a compare of the bytes.
namespace gpu_sycl {
const void *cached_device_copy(const void *h, size_t n, sycl::queue &q)
{
    static std::mutex m;
    static std::unordered_map<uint64_t, std::vector<std::pair<std::vector<unsigned char>, void *>>> cache;
    const unsigned char *b = static_cast<const unsigned char *>(h);
    uint64_t key = 1469598103934665603ULL ^ (uint64_t)n;
    for(size_t i = 0; i < n; i++) key = (key ^ b[i]) * 1099511628211ULL;
    std::lock_guard<std::mutex> lock(m);
    auto &bucket = cache[key];
    for(auto &e : bucket)
        if(e.first.size() == n && std::memcmp(e.first.data(), b, n) == 0) return e.second;
    void *d = sycl::malloc_device(n, q);
    if(!d) rmg::error("Error allocating device memory for a kernel argument. Terminating.");
    q.memcpy(d, h, n).wait();
    bucket.emplace_back(std::vector<unsigned char>(b, b + n), d);
    return d;
}
}

// Free device memory needs the Level Zero sysman interface (ZES_ENABLE_SYSMAN=1); without it half
// of the global memory is reported as free.
int gpuMemGetInfo(size_t *free_bytes, size_t *total_bytes)
{
    sycl::device dev = ct.sycl_Q.get_device();
    size_t total = dev.get_info<sycl::info::device::global_mem_size>();
    size_t freeb = total / 2;
    if(dev.has(sycl::aspect::ext_intel_free_memory))
    {
        try { freeb = dev.get_info<sycl::ext::intel::info::device::free_memory>(); }
        catch(...) { freeb = total / 2; }
    }
    if(free_bytes) *free_bytes = freeb;
    if(total_bytes) *total_bytes = total;
    return 0;
}
// Pinning of pageable memory is not needed for correctness: copies from it complete before
// gpuMemcpyAsync returns (gpu_sycl_runtime.h).
int gpuHostRegister(void *hostPtr, size_t sizeBytes, unsigned int flags)
{
    return 0;
}
int gpuHostUnregister(void *hostPtr)
{
    return 0;
}

#if 0
cudaError_t gpuMemcpyAsync (void *dst, const void *src, size_t sizeBytes, cudaMemcpyKind kind, cudaStream_t stream)
{
    return cudaMemcpyAsync (dst, src, sizeBytes, kind, stream);
}

cudaError_t gpuMemPrefetchAsync ( const void* devPtr, size_t count, int  dstDevice, cudaStream_t stream)
{
    return cudaMemPrefetchAsync (devPtr, count, dstDevice, stream);
}
cudaError_t gpuStreamCreateWithFlags (cudaStream_t *stream, unsigned int flags)
{
    return cudaStreamCreateWithFlags (stream, flags);
}
cudaError_t gpuStreamDestroy (cudaStream_t stream)
{
    return cudaStreamDestroy (stream);
}
cudaError_t gpuMemcpy2D (void *dst, size_t dpitch, const void *src, size_t spitch, size_t width, size_t height, cudaMemcpyKind kind)
{
    return cudaMemcpy2D (dst, dpitch, src, spitch, width, height, kind);
}
cudaError_t gpuDeviceReset (void)
{
    return cudaDeviceReset();
}
cudaError_t gpuSetDevice (int deviceId)
{
    return cudaSetDevice (deviceId);
}
cudaError_t gpuGetDevice (int *deviceId)
{
    return cudaGetDevice (deviceId);
}
cudaError_t gpuSetDeviceFlags (unsigned flags)
{
    return cudaSetDeviceFlags (flags);
}
cudaError_t gpuHostRegister(void *hostPtr, size_t sizeBytes, unsigned int flags)
{   
    return cudaHostRegister(hostPtr, sizeBytes, flags);
}
cudaError_t gpuHostUnregister(void *hostPtr)	
{
    return cudaHostUnregister(hostPtr);
}
cudaError_t gpuGetDeviceCount(int *count)
{
    return cudaGetDeviceCount(count);
}
#endif
#else
void gpuMalloc(void **ptr, size_t size)
{
    ptr = NULL;
}
void gpuFree(void *ptr)
{}
#endif

