/*
 *
 * Copyright 2014 The RMG Project Developers. See the COPYRIGHT file 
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

#include <complex>

#include "FiniteDiff.h"
#include "const.h"
#include "rmgtypedefs.h"
#include "typedefs.h"
#include "rmg_error.h"
#include "RmgTimer.h"
#include "rmg_reduce.h"
#include "GpuAlloc.h"
#include "Gpufuncs.h"
#include "Kpoint.h"
#include "Subdiag.h"
#include "rmg_gemm.h"
#include "blas.h"
#include "blacs.h"
#include "RmgMatrix.h"
#include "Functional.h"
#include "rmg_hvector.h"
#include "rmg_dvector.h"


#include "common_prototypes.h"
#include "common_prototypes1.h"
#include "transition.h"


template <typename KpointType>
void PsiUpdate (int nstates, int pbasis_noncoll, KpointType *distAij, int dist_length, int *desca, KpointType *psi, KpointType *hpsi, KpointType *matrix_diag);

template void PsiUpdate<double> (int nstates, int pbasis_noncoll, double *distAij, int dist_length, int *desca, 
        double *psi, double *hpsi, double *matrix_diag);
template void PsiUpdate<std::complex<double>> (int nstates, int pbasis_noncoll, std::complex<double> *distAij, int dist_length, int *desca, 
        std::complex<double> *psi, std::complex<double> *hpsi, std::complex<double> *matrix_diag);

template <typename KpointType>
void PsiUpdate (int nstates, int pbasis_noncoll, KpointType *distAij, int dist_length, int *desca, KpointType *psi_dev, KpointType *hpsi, KpointType *matrix_diag)
{
    RmgTimer *RT1;

    // for GPU version, psi_dev should be already copied into GPU memory
    int ictxt=desca[1], mb=desca[4], nb=desca[5], mxllda = desca[8];
    int mycol, myrow, nprow, npcol;
    Cblacs_gridinfo(ictxt, &nprow, &npcol, &myrow, &mycol);

    KpointType alpha(1.0);
    KpointType beta(0.0);
    // Begin rotation
    //
    char *trans_n = "n";
#if (HIP_ENABLED || CUDA_ENABLED) && GPU_AWARE_MPI

    rmg::dvector<KpointType> block_matrix(nb*nstates);
    rmg::dvector<KpointType> d_distAij(dist_length);

    gpuMemcpy(d_distAij.data(), distAij, (size_t)dist_length * sizeof(KpointType), gpuMemcpyHostToDevice);

    int num_blocks = (nstates + nb -1)/nb;
    for(int ib = 0; ib < num_blocks; ib++)
    {
        int this_block_size_row;
        this_block_size_row = std::min(mb, nstates - mb * ib);

        RT1 = new RmgTimer("4-Diagonalization: Update orbitals: gather");
        size_t size_mat = this_block_size_row * nstates;

        gpu_psi_gather<KpointType>(block_matrix.data(), d_distAij.data(), this_block_size_row, nstates, num_blocks,
                       nb, mb, mxllda, ib, myrow, mycol, nprow, npcol);

        rmg::block_allreduce(block_matrix.data(), size_mat, pct.grid_comm);
//        KpointType *bptr = block_matrix.data();
//        for(int i = 0; i < this_block_size_row; i++) matrix_diag[i] = bptr[i * nstates + ib*mb + i];
        delete RT1;

        RT1 = new RmgTimer("4-Diagonalization: Update orbitals: gemm");
        rmg::gemm(trans_n, trans_n, pbasis_noncoll, this_block_size_row, nstates, alpha,
                psi_dev, pbasis_noncoll, block_matrix.data(), nstates,
                beta, &hpsi[ib*nb*pbasis_noncoll], pbasis_noncoll);
        delete RT1;

    }

#else

    rmg::hvector<KpointType> block_matrix(nb*nstates);

    int num_blocks = (nstates + nb -1)/nb;

    for(int ib = 0; ib < num_blocks; ib++)
    {
        int this_block_size_row;
        this_block_size_row = std::min(mb, nstates - mb * ib);

        RT1 = new RmgTimer("4-Diagonalization: Update orbitals: gather");
        size_t size_mat = this_block_size_row * nstates;
        for(size_t i = 0; i < size_mat; i++) block_matrix[i] = 0.0;
        for(int jb = 0; jb < num_blocks; jb++)
        {
            int this_block_size_col;
            this_block_size_col = std::min(nb, nstates - nb * jb);

            if(myrow == jb%nprow && mycol == ib%npcol)
            {
                for(int i = 0; i < this_block_size_row; i++)
                {
                    for(int j = 0; j < this_block_size_col; j++)
                    {
                        block_matrix[i * nstates + jb * nb + j] = distAij[ ((ib/npcol) * mb + i) * mxllda + (jb/nprow) * nb + j];

                    }
                }
            }
        }

        rmg::block_allreduce(block_matrix.data(), size_mat, pct.grid_comm);
//        if(pct.imgpe == 0 && pct.gridpe == 0) 
//            for(int i = 0; i < this_block_size_row; i++)
//                for(int j = 0; j < nstates; j++) printf("\n %d %d %f eee", i+ib*nb, j,block_matrix[i*nstates + j]); 

        KpointType *bptr = block_matrix.data();
        for(int i = 0; i < this_block_size_row; i++) matrix_diag[i] = bptr[i * nstates + ib*mb + i];
        delete RT1;



        RT1 = new RmgTimer("4-Diagonalization: Update orbitals: gemm");
        rmg::gemm(trans_n, trans_n, pbasis_noncoll, this_block_size_row, nstates, alpha, 
                psi_dev, pbasis_noncoll, block_matrix.data(), nstates, 
                beta, &hpsi[ib*nb*pbasis_noncoll], pbasis_noncoll);
        delete RT1;

    }
#endif
}
