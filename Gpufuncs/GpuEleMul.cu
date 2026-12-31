/*
 *
 * Copyright 2018 The RMG Project Developers. See the COPYRIGHT file 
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

// Element-wise product dy = dx * dy (dx real), for real and complex dy. One source for CUDA and HIP.

#if HIP_ENABLED || CUDA_ENABLED

#include "GpufuncsCommon.h"

template <typename T>
__global__ void MulVec(const double *dx, T *dy, size_t n)
{
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    for (size_t i = idx; i < n; i += (size_t)gridDim.x * blockDim.x) dy[i] = gpu_scale(dy[i], dx[i]);
}

template <typename T>
static void GpuEleMulImpl(double *dx, T *dy, int n, gpuStream_t stream)
{
    gpuStreamSynchronize(stream);
    int blockSize = 128;
    MulVec<<<gpu_num_blocks(n, blockSize), blockSize, 0, stream>>>(dx, dy, (size_t)n);
    gpuStreamSynchronize(stream);
}

void GpuEleMul(double *dx, double *dy, int n, gpuStream_t stream)
{
    GpuEleMulImpl(dx, dy, n, stream);
}

void GpuEleMul(double *dx, std::complex<double> *dy, int n, gpuStream_t stream)
{
    GpuEleMulImpl(dx, gpu_dev_ptr(dy), n, stream);
}

void GpuEleMul(double *dx, std::complex<float> *dy, int n, gpuStream_t stream)
{
    GpuEleMulImpl(dx, gpu_dev_ptr(dy), n, stream);
}

#endif
