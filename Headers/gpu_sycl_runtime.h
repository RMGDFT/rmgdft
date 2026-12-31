/*
 *
 * Copyright 2026 The RMG Project Developers. See the COPYRIGHT file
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

#ifndef RMG_GPU_SYCL_RUNTIME_H
#define RMG_GPU_SYCL_RUNTIME_H 1

// SYCL implementation of the gpu* runtime names and of the kernel launch used by the GPU sources
// that are written for HIP and CUDA (Gpufuncs/*.cu and the solver headers they include).
//
// Streams are in-order SYCL queues on the context and device of ct.sycl_Q (gpuStream_t is a
// sycl::queue *); a null stream is ct.sycl_Q itself. Copies that involve pageable host memory
// complete before gpuMemcpyAsync returns, as they do with CUDA and HIP, so callers may reuse or
// read such host buffers right away. Kernels keep their HIP/CUDA bodies: GPU_LAUNCH runs them in a
// parallel_for over the same grid and block shape (x fastest), and threadIdx, blockIdx, blockDim,
// gridDim and __syncthreads() are mapped onto the work item that executes them. Shared memory is
// declared with GPU_SHARED_ARRAY (group local memory).

#if SYCL_ENABLED

#include <sycl/sycl.hpp>
#include <cstddef>
#include <cstring>
#include <type_traits>

#ifndef gpuError_t
#define gpuError_t int
#endif
#ifndef gpuMemcpyHostToDevice
#define gpuMemcpyHostToDevice 0
#endif
#ifndef gpuMemcpyDeviceToHost
#define gpuMemcpyDeviceToHost 1
#endif
#ifndef gpuMemcpyDefault
#define gpuMemcpyDefault 2
#endif
#ifndef gpuMemcpyDeviceToDevice
#define gpuMemcpyDeviceToDevice 3
#endif
#ifndef gpuMemcpyHostToHost
#define gpuMemcpyHostToHost 4
#endif
#ifndef gpuSuccess
#define gpuSuccess 0
#endif
#ifndef gpuStreamDefault
#define gpuStreamDefault 0
#endif
#ifndef gpuStreamNonBlocking
#define gpuStreamNonBlocking 1
#endif
#ifndef gpuHostRegisterDefault
#define gpuHostRegisterDefault 0
#endif
#ifndef gpuHostRegisterPortable
#define gpuHostRegisterPortable 1
#endif
#ifndef gpuHostRegisterMapped
#define gpuHostRegisterMapped 2
#endif

typedef sycl::queue *gpuStream_t;

// Defined in Misc/GpuMem.cpp.
sycl::queue &rmg_sycl_default_queue(void);
void rmg_sycl_register_queue(sycl::queue *q);
void rmg_sycl_unregister_queue(sycl::queue *q);
void rmg_sycl_wait_all(void);
int gpuMalloc(void **ptr, size_t size);
int gpuMallocHost(void **ptr, size_t size);
int gpuFree(void *ptr);
int gpuFreeHost(void *ptr);
int gpuMemcpy(void *dst, const void *src, size_t sizeBytes, int kind);
int gpuHostRegister(void *hostPtr, size_t sizeBytes, unsigned int flags);
int gpuHostUnregister(void *hostPtr);
int gpuMemGetInfo(size_t *free_bytes, size_t *total_bytes);

// Typed pointers, as hipMalloc and cudaMalloc accept them.
template <typename T> inline int gpuMalloc(T **ptr, size_t size) { return gpuMalloc(reinterpret_cast<void **>(ptr), size); }
template <typename T> inline int gpuMallocHost(T **ptr, size_t size) { return gpuMallocHost(reinterpret_cast<void **>(ptr), size); }

inline sycl::queue &gpu_sycl_queue(gpuStream_t s) { return s ? *s : rmg_sycl_default_queue(); }

inline bool gpu_sycl_is_usm(const void *p, const sycl::queue &q)
{
    return sycl::get_pointer_type(p, q.get_context()) != sycl::usm::alloc::unknown;
}

// True when a copy of this kind touches pageable (non-USM) host memory: CUDA and HIP complete such
// copies before returning, and RMG's GPU code relies on it.
inline bool gpu_sycl_pageable(const void *dst, const void *src, int kind, const sycl::queue &q)
{
    if(kind == gpuMemcpyHostToDevice) return !gpu_sycl_is_usm(src, q);
    if(kind == gpuMemcpyDeviceToHost) return !gpu_sycl_is_usm(dst, q);
    if(kind == gpuMemcpyDeviceToDevice) return false;
    return !gpu_sycl_is_usm(src, q) || !gpu_sycl_is_usm(dst, q);
}

inline int gpuMemcpyAsync(void *dst, const void *src, size_t bytes, int kind, gpuStream_t s)
{
    if(bytes == 0) return 0;
    sycl::queue &q = gpu_sycl_queue(s);
    if(kind == gpuMemcpyHostToHost)
    {
        q.wait();
        std::memcpy(dst, src, bytes);
        return 0;
    }
    sycl::event e = q.memcpy(dst, src, bytes);
    if(gpu_sycl_pageable(dst, src, kind, q)) e.wait();
    return 0;
}

inline int gpuMemcpy2DAsync(void *dst, size_t dpitch, const void *src, size_t spitch, size_t width,
                            size_t height, int kind, gpuStream_t s)
{
    if(width == 0 || height == 0) return 0;
    sycl::queue &q = gpu_sycl_queue(s);
    sycl::event e = q.ext_oneapi_memcpy2d(dst, dpitch, src, spitch, width, height);
    if(gpu_sycl_pageable(dst, src, kind, q)) e.wait();
    return 0;
}

inline int gpuMemsetAsync(void *ptr, int value, size_t bytes, gpuStream_t s)
{
    if(bytes) gpu_sycl_queue(s).memset(ptr, value, bytes);
    return 0;
}

inline int gpuMemset(void *ptr, int value, size_t bytes)
{
    if(bytes) rmg_sycl_default_queue().memset(ptr, value, bytes).wait();
    return 0;
}

inline int gpuStreamSynchronize(gpuStream_t s)
{
    gpu_sycl_queue(s).wait_and_throw();
    return 0;
}

inline int gpuDeviceSynchronize(void)
{
    rmg_sycl_wait_all();
    return 0;
}

inline int gpuStreamCreate(gpuStream_t *s)
{
    sycl::queue &d = rmg_sycl_default_queue();
    *s = new sycl::queue(d.get_context(), d.get_device(), sycl::property::queue::in_order());
    rmg_sycl_register_queue(*s);
    return 0;
}

inline int gpuStreamCreateWithFlags(gpuStream_t *s, unsigned int) { return gpuStreamCreate(s); }

inline int gpuStreamDestroy(gpuStream_t s)
{
    if(!s) return 0;
    s->wait();
    rmg_sycl_unregister_queue(s);
    delete s;
    return 0;
}

#ifndef gpuErrorNotReady
#define gpuErrorNotReady 600
#endif
// 0 when everything queued on s has completed, gpuErrorNotReady otherwise.
inline int gpuStreamQuery(gpuStream_t s)
{
    return gpu_sycl_queue(s).ext_oneapi_empty() ? 0 : gpuErrorNotReady;
}

inline int gpuGetLastError(void) { return 0; }
inline const char *gpuGetErrorString(int) { return "SYCL error (see the asynchronous exception handler)"; }

// ------------------------------------------------------------------------------------------------
// Kernels. GPU sources keep the HIP/CUDA kernel syntax for bodies; the qualifiers are empty here.
// ------------------------------------------------------------------------------------------------
#ifndef __global__
#define __global__
#endif
#ifndef __device__
#define __device__
#endif
#ifndef __host__
#define __host__
#endif
#ifndef __forceinline__
#define __forceinline__ inline __attribute__((always_inline))
#endif
#ifndef __align__
#define __align__(n) alignas(n)
#endif

struct dim3
{
    unsigned int x, y, z;
    constexpr dim3(unsigned int vx = 1, unsigned int vy = 1, unsigned int vz = 1) : x(vx), y(vy), z(vz) {}
};

namespace gpu_sycl {
struct idx3 { unsigned int x, y, z; };
inline sycl::nd_item<3> item(void)
{
#if defined(__INTEL_LLVM_COMPILER) && (__INTEL_LLVM_COMPILER >= 20250000)
    return sycl::ext::oneapi::this_work_item::get_nd_item<3>();
#else
    return sycl::ext::oneapi::experimental::this_nd_item<3>();
#endif
}
// SYCL dimension 2 is the fastest, as x is for HIP and CUDA.
inline idx3 thread_idx(void) { auto it = item(); return {(unsigned)it.get_local_id(2), (unsigned)it.get_local_id(1), (unsigned)it.get_local_id(0)}; }
inline idx3 block_idx(void) { auto it = item(); return {(unsigned)it.get_group(2), (unsigned)it.get_group(1), (unsigned)it.get_group(0)}; }
inline idx3 block_dim(void) { auto it = item(); return {(unsigned)it.get_local_range(2), (unsigned)it.get_local_range(1), (unsigned)it.get_local_range(0)}; }
inline idx3 grid_dim(void) { auto it = item(); return {(unsigned)it.get_group_range(2), (unsigned)it.get_group_range(1), (unsigned)it.get_group_range(0)}; }
inline void sync_threads(void) { sycl::group_barrier(item().get_group()); }

// Kernel arguments larger than this go to the kernel through device memory: Intel GPUs limit the
// kernel arguments to about 2 KB, while CUDA and HIP pass the stencil tables (2.7 to 4.7 KB) by value.
constexpr size_t big_arg_bytes = 512;
template <class T> struct big_arg { const T *p; };
// Device copy of n bytes at h, kept for the rest of the run and shared by equal contents (GpuMem.cpp).
const void *cached_device_copy(const void *h, size_t n, sycl::queue &q);
template <class T> inline auto to_kernel_arg(const T &a, sycl::queue &q)
{
    if constexpr (sizeof(T) > big_arg_bytes)
    {
        static_assert(std::is_trivially_copyable_v<T>, "large kernel arguments must be trivially copyable");
        return big_arg<T>{static_cast<const T *>(cached_device_copy(&a, sizeof(T), q))};
    }
    else
        return a;
}
template <class T> inline const T &from_kernel_arg(const T &a) { return a; }
template <class T> inline const T &from_kernel_arg(const big_arg<T> &a) { return *a.p; }

// Runs k(args...) in every work item. The arguments are evaluated on the host and copied into the
// kernel by value (a lambda capture of the call would capture this in member functions); large ones
// are read from device memory (kernels take them as GPU_BIG_ARG, a const reference in SYCL builds).
template <class K, class... A> inline void launch(gpuStream_t s, dim3 g, dim3 b, K k, A... args)
{
    if(g.x == 0 || g.y == 0 || g.z == 0) return;
    sycl::queue &q = gpu_sycl_queue(s);
    sycl::range<3> local(b.z, b.y, b.x);
    sycl::range<3> global((size_t)g.z * b.z, (size_t)g.y * b.y, (size_t)g.x * b.x);
    auto submit = [&](auto... kargs) {
        q.parallel_for(sycl::nd_range<3>(global, local), [=](sycl::nd_item<3>) { k(from_kernel_arg(kargs)...); });
    };
    submit(to_kernel_arg(args, q)...);
}
// A queue that lives for the whole run, for objects that are made and destroyed often (the exact
// exchange objects are made for every Vexx call) but keep oneMKL DFT descriptors committed to it.
inline gpuStream_t persistent_queue(int which)
{
    static gpuStream_t q[4] = {nullptr, nullptr, nullptr, nullptr};
    if(!q[which]) gpuStreamCreate(&q[which]);
    return q[which];
}

// Number of transforms of the oneMKL DFT descriptor used for a batch of nb transforms: the next
// power of two, at most max_nb. Committing a descriptor compiles its kernels (seconds on PVC), so
// a partial batch reuses one of a few sizes and runs some extra transforms on unused buffer slots.
inline int dft_batch_count(int nb, int max_nb)
{
    int p = 1;
    while(p < nb) p <<= 1;
    return (p < max_nb) ? p : max_nb;
}
} // namespace gpu_sycl

#define threadIdx (gpu_sycl::thread_idx())
#define blockIdx (gpu_sycl::block_idx())
#define blockDim (gpu_sycl::block_dim())
#define gridDim (gpu_sycl::grid_dim())
#define __syncthreads() gpu_sycl::sync_threads()

#define GPU_STRIP(...) __VA_ARGS__
// Kernel parameter of a large by-value argument (see gpu_sycl::big_arg_bytes).
#define GPU_BIG_ARG(...) const __VA_ARGS__ &
// The launch passes large arguments by value and gpu_sycl::launch moves them to device memory.
#define GPU_BIG_ARG_PASS(x, stream) (x)
#define GPU_BIG_ARG_REF(x) (x)
#define GPU_CHECK_LAUNCH(name) do { } while(0)

// Statically sized shared memory of a block.
#define GPU_SHARED_ARRAY(T, name, N) \
    auto &name = *sycl::ext::oneapi::group_local_memory_for_overwrite<T[N]>(gpu_sycl::item().get_group())

// kernel(args...) on a grid of blocks; kernel is parenthesized (it may hold template arguments).
// Dynamic shared memory (shmem > 0) is not supported.
#define GPU_LAUNCH(kernel, grid, block, shmem, stream, ...) \
    gpu_sycl::launch((stream), dim3(grid), dim3(block), [](auto... gpu_a) { GPU_STRIP kernel(gpu_a...); } __VA_OPT__(,) __VA_ARGS__)

#endif
#endif
