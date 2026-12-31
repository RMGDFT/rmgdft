/*
 *
 * Copyright (c) 2014, Emil Briggs
 * All rights reserved.
 * 
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *     * Redistributions of source code must retain the above copyright
 *       notice, this list of conditions and the following disclaimer.
 *     * Redistributions in binary form must reproduce the above copyright
 *       notice, this list of conditions and the following disclaimer in the
 *       documentation and/or other materials provided with the distribution.
 *     * Neither the name of the <organization> nor the
 *       names of its contributors may be used to endorse or promote products
 *       derived from this software without specific prior written permission.

 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
 * WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL <COPYRIGHT HOLDER> BE LIABLE FOR ANY
 * DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
 * ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 * 
*/

#pragma once

#ifndef RMG_ERROR_H
#define RMG_ERROR_H 1

#if __cplusplus
#include <cstdio>
#include <mpi.h>
#include <source_location>


#if HIP_ENABLED
#include <hip/hip_runtime_api.h>
#include <hipblas/hipblas.h>
#include <rocblas/rocblas.h>
    #if USE_NCCL
    #include "rccl/rccl.h"
    #endif
#endif


#if CUDA_ENABLED
#include <cuda.h>
#include <cuda_runtime_api.h>
#include <cublas_v2.h>
#include <cusolverDn.h>
    #if USE_NCCL
    #include "nccl.h"
        #if NCCL_VERSION_CODE >= NCCL_VERSION(2,28,0)
        #include "nccl_device.h"
        #endif
    #endif
#endif


namespace rmg
{
    void error(char const *message, std::source_location loc = std::source_location::current());
    void error_set_print(int doprint);
    void writefile(int fd, const void *buf, ssize_t count, std::source_location loc = std::source_location::current());
    void readfile(int fd, void *buf, ssize_t count, std::source_location loc = std::source_location::current());

#if CUDA_ENABLED
    void error(cublasStatus_t custat, std::source_location loc = std::source_location::current());
    void error(cudaError_t custat, std::source_location loc = std::source_location::current());
    void error(cusolverStatus_t custat, std::source_location loc = std::source_location::current());
    void error(CUresult custat, std::source_location loc = std::source_location::current());
#endif

#if HIP_ENABLED
    void error(hipblasStatus_t hipstat, std::source_location loc = std::source_location::current());
    void error(hipError_t hipstat, std::source_location loc = std::source_location::current());
    void error(rocblas_status rocstat, std::source_location loc = std::source_location::current());
#endif
#if SYCL_ENABLED
    // The SYCL gpu* runtime wrappers (GpuMem.cpp, gpu_sycl_runtime.h) return 0 on success.
    inline void error(int status, std::source_location loc = std::source_location::current())
    {
        if(status != 0) error("GPU runtime call failed", loc);
    }
#endif
#if USE_NCCL
    void error(ncclResult_t nccl_res, std::source_location loc = std::source_location::current());
#endif


}

#endif


#endif
