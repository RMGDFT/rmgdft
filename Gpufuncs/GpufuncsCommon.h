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

#ifndef RMG_GPUFUNCS_COMMON_H
#define RMG_GPUFUNCS_COMMON_H

// Shared setup for Gpufuncs sources that are compiled by both nvcc (CUDA builds) and hipcc
// (HIP builds). Device memory, copies and streams use RMG's gpu* names: GpuAlloc.h (checked
// wrappers such as gpuFree, gpuStreamSynchronize, gpuMemcpyAsync) must come before
// rmgtypedefs.h, which defines the remaining gpu* names (gpuMalloc, gpuMemcpyDefault, ...) as the
// raw runtime calls. Kernels use gpucx::complex for complex arithmetic: cuda::std::complex with
// CUDA, std::complex with HIP (as the HIP sources always did). Both have the layout of
// std::complex, so host wrappers pass std::complex data with gpu_dev_ptr().

#if HIP_ENABLED || CUDA_ENABLED

#include <complex>
#include <cstddef>
#if HIP_ENABLED
    #include <hip/hip_runtime.h>
    namespace gpucx = std;
#else
    #include <cuda_runtime.h>
    #include <cuda/std/complex>
    namespace gpucx = cuda::std;
#endif

#include "GpuAlloc.h"
#include "rmgtypedefs.h"
#include "rmg_error.h"
#include "Gpufuncs.h"

// Device-side type for a host element type: std::complex<T> becomes gpucx::complex<T>.
template <typename T> struct gpu_dev_type { using type = T; };
template <typename T> struct gpu_dev_type<std::complex<T>> { using type = gpucx::complex<T>; };
template <typename T> using gpu_dev_t = typename gpu_dev_type<T>::type;

template <typename T> inline gpu_dev_t<T> *gpu_dev_ptr(T *p) { return reinterpret_cast<gpu_dev_t<T> *>(p); }
template <typename T> inline const gpu_dev_t<T> *gpu_dev_ptr(const T *p) { return reinterpret_cast<const gpu_dev_t<T> *>(p); }

// |z|^2, for real and complex values.
__host__ __device__ inline float gpu_norm(float x) { return x * x; }
__host__ __device__ inline double gpu_norm(double x) { return x * x; }
template <typename T> __host__ __device__ inline T gpu_norm(const gpucx::complex<T> &z)
{
    return z.real() * z.real() + z.imag() * z.imag();
}

// Re(a * conj(b)), for real and complex values.
__host__ __device__ inline float gpu_re_dot(float a, float b) { return a * b; }
__host__ __device__ inline double gpu_re_dot(double a, double b) { return a * b; }
template <typename T> __host__ __device__ inline T gpu_re_dot(const gpucx::complex<T> &a, const gpucx::complex<T> &b)
{
    return a.real() * b.real() + a.imag() * b.imag();
}

// v * s with a double scale factor, computed in double and rounded once to the type of v.
__host__ __device__ inline float gpu_scale(float v, double s) { return (float)(v * s); }
__host__ __device__ inline double gpu_scale(double v, double s) { return v * s; }
template <typename T> __host__ __device__ inline gpucx::complex<T> gpu_scale(const gpucx::complex<T> &v, double s)
{
    return gpucx::complex<T>((T)(v.real() * s), (T)(v.imag() * s));
}

// Number of blocks of block_size threads that cover n elements.
inline int gpu_num_blocks(size_t n, int block_size)
{
    size_t nb = (n + (size_t)block_size - 1) / (size_t)block_size;
    return (int)(nb > 0 ? nb : 1);
}

#endif
#endif
