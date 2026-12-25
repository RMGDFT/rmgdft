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

/*
   Used in the TDDFT code: copies this rank's rows of the density matrix into the tiled device
   matrix and subtracts the occupations on the diagonal. One source for CUDA and HIP.
*/

#if HIP_ENABLED || CUDA_ENABLED

#include "GpufuncsCommon.h"

const int nTPB = 128;

template <typename T1, typename T2>
__global__ void RhomatrixConvert(T1 *rho_matrix_dev, const T2 *rho_matrix, const double *occ_dev, const int numst, const int myrank, const int nprocs)
{
    size_t tile_size = numst * numst/nprocs;
    size_t pidx = blockIdx.x*nTPB;
    int j = pidx + threadIdx.x;
    if(j < numst)
    {
        for(int i = 0; i < numst/nprocs; i++)
        {
            if(myrank * numst/nprocs + i == j) 
                rho_matrix_dev[myrank * tile_size + i * numst + j] = T1(rho_matrix[i * numst + j] - occ_dev[j]);
            else
                rho_matrix_dev[myrank * tile_size + i * numst + j] = T1(rho_matrix[i * numst + j]);
        }
    }
}

// Gamma point: real device matrix from the real part of the complex density matrix.
template <typename T>
__global__ void RhomatrixConvertGamma(T *rho_matrix_dev, const gpucx::complex<double> *rho_matrix, const double *occ_dev, const int numst, const int myrank, const int nprocs)
{
    size_t tile_size = numst * numst/nprocs;
    size_t pidx = blockIdx.x*nTPB;
    int j = pidx + threadIdx.x;
    if(j < numst)
    {
        for(int i = 0; i < numst/nprocs; i++)
        {
            if(myrank * numst/nprocs + i == j) 
                rho_matrix_dev[myrank * tile_size + i * numst + j] = rho_matrix[i * numst + j].real() - occ_dev[j];
            else
                rho_matrix_dev[myrank * tile_size + i * numst + j] = rho_matrix[i * numst + j].real();
        }
    }
}

void GpuRhomatrixConvert(double *rho_matrix_dev, double *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs)
{
    int nblocks = numst / nTPB + 1;
    RhomatrixConvert<<<nblocks, nTPB>>>(rho_matrix_dev, rho_matrix, occ_dev, numst, myrank, nprocs);
}

void GpuRhomatrixConvert(float *rho_matrix_dev, double *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs)
{
    int nblocks = numst / nTPB + 1;
    RhomatrixConvert<<<nblocks, nTPB>>>(rho_matrix_dev, rho_matrix, occ_dev, numst, myrank, nprocs);
}

void GpuRhomatrixConvert(double *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs)
{
    int nblocks = numst / nTPB + 1;
    RhomatrixConvertGamma<<<nblocks, nTPB>>>(rho_matrix_dev, gpu_dev_ptr(rho_matrix), occ_dev, numst, myrank, nprocs);
}

void GpuRhomatrixConvert(float *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs)
{
    int nblocks = numst / nTPB + 1;
    RhomatrixConvertGamma<<<nblocks, nTPB>>>(rho_matrix_dev, gpu_dev_ptr(rho_matrix), occ_dev, numst, myrank, nprocs);
}

void GpuRhomatrixConvert(std::complex<double> *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs)
{
    int nblocks = numst / nTPB + 1;
    RhomatrixConvert<<<nblocks, nTPB>>>(gpu_dev_ptr(rho_matrix_dev), gpu_dev_ptr(rho_matrix), occ_dev, numst, myrank, nprocs);
}

void GpuRhomatrixConvert(std::complex<float> *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs)
{
    int nblocks = numst / nTPB + 1;
    RhomatrixConvert<<<nblocks, nTPB>>>(gpu_dev_ptr(rho_matrix_dev), gpu_dev_ptr(rho_matrix), occ_dev, numst, myrank, nprocs);
}

#endif
