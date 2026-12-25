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

// Fills a device array with a value. One source for CUDA and HIP.

#if HIP_ENABLED || CUDA_ENABLED

#include "GpufuncsCommon.h"

template <typename RmgType>
__global__ void FillMatrix(RmgType *matrix, size_t n, RmgType val)
{
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    for (size_t i = idx; i < n; i += (size_t)gridDim.x * blockDim.x) matrix[i] = val;
}

// Fills a device pointer with a floating point value. The fill is complete on return.
void GpuFill(double *dptr, int n, double fillval)
{
    gpuStream_t stream = getGpuStream();
    int blockSize = 256;
    FillMatrix<<<gpu_num_blocks(n, blockSize), blockSize, 0, stream>>>(dptr, (size_t)n, fillval);
    gpuStreamSynchronize(stream);
}

#endif
