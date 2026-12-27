#pragma once
// Kernel launch and block shared memory for all GPU back ends, from one kernel source:
//   GPU_LAUNCH((kernel<T, H>), grid, block, shmem, stream, args...)   (kernel parenthesized)
//   GPU_SHARED_ARRAY(T, name, N)                                     (static block shared array)
// HIP and CUDA expand to <<<...>>> and __shared__; SYCL maps them in gpu_sycl_runtime.h, which also
// maps threadIdx, blockIdx, blockDim, gridDim, __syncthreads and the gpu* runtime calls.
#if SYCL_ENABLED
    #include "gpu_sycl_runtime.h"
#elif HIP_ENABLED || CUDA_ENABLED
    #ifndef GPU_STRIP
    #define GPU_STRIP(...) __VA_ARGS__
    #endif
    #ifndef GPU_LAUNCH
    #define GPU_LAUNCH(kernel, grid, block, shmem, stream, ...) \
        GPU_STRIP kernel<<<(grid), (block), (shmem), (stream)>>>(__VA_ARGS__)
    #endif
    #ifndef GPU_SHARED_ARRAY
    #define GPU_SHARED_ARRAY(T, name, N) __shared__ T name[N]
    #endif
    // Kernel parameter of a large argument: by value here, a const reference to a device copy in SYCL.
    #ifndef GPU_BIG_ARG
    #define GPU_BIG_ARG(...) __VA_ARGS__
    #endif
#endif
