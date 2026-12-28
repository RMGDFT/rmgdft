#pragma once

#if HIP_ENABLED
    #include <hip/hip_runtime.h>
    #include <hipblas/hipblas.h>

    #ifndef HIP_DEVICE
    #define HIP_DEVICE __device__
    #endif
    #ifndef HIP_GLOBAL
    #define HIP_GLOBAL __global__
    #endif
    #ifndef HIP_HOST_DEVICE
    #define HIP_HOST_DEVICE __host__ __device__
    #endif
    #ifndef HIP_RESTRICT
    #define HIP_RESTRICT __restrict__
    #endif

    using gpuStream_t = hipStream_t;
    using gpuError_t  = hipError_t;
    #define gpuSuccess              hipSuccess
    #define gpuMalloc               hipMalloc
    #define gpuFree                 hipFree
    #define gpuMemcpy               hipMemcpy
    #define gpuMemcpyAsync          hipMemcpyAsync
    #define gpuMemsetAsync          hipMemsetAsync
    #define gpuMemcpyHostToDevice   hipMemcpyHostToDevice
    #define gpuMemcpyDeviceToHost   hipMemcpyDeviceToHost
    #define gpuMemcpyDeviceToDevice hipMemcpyDeviceToDevice
    #define gpuStreamSynchronize    hipStreamSynchronize
    #define gpuGetLastError         hipGetLastError
    #define gpuGetErrorString       hipGetErrorString
    #define gpuMemoryTypeDevice     hipMemoryTypeDevice
    #define gpuPointerAttribute_t   hipPointerAttribute_t
    #define gpuPointerGetAttributes hipPointerGetAttributes
#endif

#if CUDA_ENABLED
    #include <cuda_runtime.h>
    #include <cublas_v2.h>

    #ifndef HIP_DEVICE
    #define HIP_DEVICE __device__
    #endif
    #ifndef HIP_GLOBAL
    #define HIP_GLOBAL __global__
    #endif
    #ifndef HIP_HOST_DEVICE
    #define HIP_HOST_DEVICE __host__ __device__
    #endif
    #ifndef HIP_RESTRICT
    #define HIP_RESTRICT __restrict__
    #endif

    using gpuStream_t = cudaStream_t;
    using gpuError_t  = cudaError_t;
    #define gpuSuccess              cudaSuccess
    #define gpuMalloc               cudaMalloc
    #define gpuFree                 cudaFree
    #define gpuMemcpy               cudaMemcpy
    #define gpuMemcpyAsync          cudaMemcpyAsync
    #define gpuMemsetAsync          cudaMemsetAsync
    #define gpuMemcpyHostToDevice   cudaMemcpyHostToDevice
    #define gpuMemcpyDeviceToHost   cudaMemcpyDeviceToHost
    #define gpuMemcpyDeviceToDevice cudaMemcpyDeviceToDevice
    #define gpuStreamSynchronize    cudaStreamSynchronize
    #define gpuGetLastError         cudaGetLastError
    #define gpuGetErrorString       cudaGetErrorString
    #define gpuMemoryTypeDevice     cudaMemoryTypeDevice
    #define gpuPointerAttribute_t   cudaPointerAttributes
    #define gpuPointerGetAttributes cudaPointerGetAttributes
#endif


#if SYCL_ENABLED
    #include "gpu_sycl_runtime.h"
    #ifndef HIP_DEVICE
    #define HIP_DEVICE
    #endif
    #ifndef HIP_GLOBAL
    #define HIP_GLOBAL
    #endif
    #ifndef HIP_HOST_DEVICE
    #define HIP_HOST_DEVICE
    #endif
    #ifndef HIP_RESTRICT
    #define HIP_RESTRICT __restrict__
    #endif
    #define gpuMemoryTypeDevice 2
#endif

// Kernel launch and block shared memory for all GPU back ends.
#include "gpu_launch.h"
