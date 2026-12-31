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
#include "rmgthreads.h"
#include "RmgTimer.h"
#include "RmgThread.h"
#include "rmg_reduce.h"
#include "Kpoint.h"
#include "rmg_gemm.h"
#include "Gpufuncs.h"
#include "Subdiag.h"
#include "GpuAlloc.h"

#include "blas.h"
#include "Solvers.h"
#include "Functional.h"
#include <cstdlib>
#include "RmgMatrix.h"
#include "blas_driver.h"

#include "common_prototypes.h"
#include "common_prototypes1.h"
#include "transition.h"
#include "rmg_hvector.h"

#if CUDA_ENABLED
#include <cuda.h>
#include <cuda_runtime_api.h>
#include <cublas_v2.h>
#endif



template void Kpoint<double>::Subdiag(double *, double *, int, bool);
template void Kpoint<std::complex<double>>::Subdiag(double *, double *, int, bool);

template <class KpointType> void Kpoint<KpointType>::Subdiag (double *vtot_eig, double *vxc_psi, int subdiag_driver, bool use_symmetric)
{
    RmgTimer RT0("4-Diagonalization");

    double vel = L->get_omega() / ((double)((size_t)G->get_NX_GRID(1) * (size_t)G->get_NY_GRID(1) * (size_t)G->get_NZ_GRID(1)));

    // For MPI routines
    int factor = 1;
    if(!ct.is_gamma) factor = 2;

    int pbasis_noncoll = pbasis * ct.noncoll_factor;
    // State array is 4 * the number of states in length but memory above
    // the first set of nstates is unused in this routine so we can use it
    // as temporary space.
    KpointType *tmp_arrayT = Kstates[0].psi;
    tmp_arrayT += nstates * pbasis_noncoll ;

    // Apply operators on each wavefunction
    RmgTimer *RT1 = new RmgTimer("4-Diagonalization: Hpsi");
    KpointType *h_psi = (KpointType *)tmp_arrayT;
    ApplyBlockedHamiltonian(this, h_psi, vtot_eig, vxc_psi);
    delete(RT1);
    rmg::sync_device();

    // Operators applied and we now have h_psi:  A|psi> + BV|psi> + B|beta>dnm<beta|psi>
    // The distributed solvers are handled in a different routine now
    if(ct.subdiag_driver == SUBDIAG_SCALAPACK || ct.subdiag_driver == SUBDIAG_ELPA)
    {
        static Scalapack *SP  = NULL;
        if(SP == NULL)
        {
            int last = !ct.use_folded_spectrum;
            SP = new Scalapack(ct.subdiag_groups, pct.thisimg, ct.images_per_node, this->nstates,
                    ct.scalapack_block_factor, last, pct.grid_comm);
        }
        if(SP->GetN() != this->nstates)
        {
            delete SP;
            int last = !ct.use_folded_spectrum;
            SP = new Scalapack(ct.subdiag_groups, pct.thisimg, ct.images_per_node, this->nstates,
                    ct.scalapack_block_factor, last, pct.grid_comm);
        }
        if(!ct.is_gamma) use_symmetric = false;
        Subdiag_Scalapack(this, h_psi, 0, nstates, *SP, use_symmetric);
        return;
    }

    // We pad Bij since we use it as scratch space for the all reduce ops on Hij and Sij
    rmg::hvector<KpointType> gmatrix(nstates*nstates);
    rmg::hvector<KpointType> Hij(nstates*nstates);
    rmg::hvector<KpointType> Bij(nstates*nstates);
    rmg::hvector<KpointType> Sij(nstates*nstates);

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    double *eigs;
    gpuMallocHost((void **)&eigs, 2*nstates * sizeof(double));
#else
    double *eigs = new double[2*nstates];
#endif

    KpointType *D = new KpointType[2*nstates];

    //  For CPU only case psi_d is the same as orbital_storage but
    //  for HIP or CUDA its a GPU buffer.
    KpointType *psi_d = orbital_storage;
#if HIP_ENABLED || CUDA_ENABLED
    gpuMalloc((void **)&psi_d, nstates * pbasis_noncoll * sizeof(KpointType));
    gpuMemcpy(psi_d, orbital_storage, nstates * pbasis_noncoll * sizeof(KpointType), gpuMemcpyHostToDevice);
#endif

    char *trans_t = "t";
    char *trans_n = "n";
    char *trans_c = "c";
    char *trans_a = trans_t;
    if(typeid(KpointType) == typeid(std::complex<double>)) trans_a = trans_c;

    // Compute A matrix
    RT1 = new RmgTimer("4-Diagonalization: matrix setup/reduce");
    KpointType alpha(1.0);
    KpointType alphavel(vel);
    KpointType beta(0.0);

    if(ct.is_gamma)
        rmg::syrkx("L", "T", nstates, pbasis_noncoll, alphavel, psi_d, pbasis_noncoll, tmp_arrayT, pbasis_noncoll, beta, Hij.data(), nstates);
    else
        rmg::gemm(trans_a, trans_n, nstates, nstates, pbasis_noncoll, alphavel, psi_d, pbasis_noncoll, tmp_arrayT, pbasis_noncoll, beta, Hij.data(), nstates);

    // The off-diagonal elements of H and S are summed across ranks in single precision while the SCF is
    // far from convergence. Single-precision rounding of about 1e-7 relative sets a floor on how far the
    // SCF can converge (AlN with the LAPACK driver: the energy estimate stalled at 1e-10..3e-10 Ha and the
    // run took 27 SCF steps instead of 17), and limits exact exchange, which rotates the orbitals and the
    // stored vexx vectors by that much every diagonalization. Use double precision once the previous step's
    // energy change estimate is below 1e-6 Ha (well above that floor; RMG_SUBDIAG_DOUBLE_REDUCE_THR
    // changes it), once the multigrid solver has switched to double, and whenever exact exchange is active.
    // RMG_SUBDIAG_DOUBLE_REDUCE=1 always uses double, =0 only with exact exchange.
    static const int double_reduce_env = [](){ const char *e = std::getenv("RMG_SUBDIAG_DOUBLE_REDUCE");
                                               return e ? std::atoi(e) : -1; }();
    static const double double_reduce_thr = [](){ const char *e = std::getenv("RMG_SUBDIAG_DOUBLE_REDUCE_THR");
                                                  return e ? std::atof(e) : 1.0e-6; }();
    bool dbl_reduce = (ct.xc_is_hybrid && Functional::is_exx_active());
    if(double_reduce_env > 0) dbl_reduce = true;
    else if(double_reduce_env < 0)
    {
        if(MgUseDoublePrecision()) dbl_reduce = true;
        if(ct.scf_steps > 0 && (std::fabs(ct.scf_accuracy) + ct.scf_accuracy_mag) < double_reduce_thr) dbl_reduce = true;
    }
    const bool is_cmplx = (typeid(KpointType) == typeid(std::complex<double>));
    const size_t tr_count = (size_t)(nstates+2)*(size_t)nstates * (size_t)factor / 2;
    auto pack_tr = [&](KpointType *sq, KpointType *tr) {
        if(dbl_reduce) {
            if(is_cmplx) PackSqToTr("L", nstates, (std::complex<double> *)sq, nstates, (std::complex<double> *)tr);
            else         PackSqToTr("L", nstates, (double *)sq, nstates, (double *)tr);
        } else {
            if(is_cmplx) PackSqToTr("L", nstates, (std::complex<double> *)sq, nstates, (std::complex<float> *)tr);
            else         PackSqToTr("L", nstates, (double *)sq, nstates, (float *)tr);
        }
    };
    auto unpack_tr = [&](KpointType *sq, KpointType *tr) {
        if(dbl_reduce) {
            if(is_cmplx) UnPackSqToTr("L", nstates, (std::complex<double> *)sq, nstates, (std::complex<double> *)tr);
            else         UnPackSqToTr("L", nstates, (double *)sq, nstates, (double *)tr);
        } else {
            if(is_cmplx) UnPackSqToTr("L", nstates, (std::complex<double> *)sq, nstates, (std::complex<float> *)tr);
            else         UnPackSqToTr("L", nstates, (double *)sq, nstates, (float *)tr);
        }
    };
    auto reduce_tr = [&](KpointType *tr) {
        if(dbl_reduce) rmg::block_allreduce((double *)tr, tr_count, grid_comm);
        else           rmg::block_allreduce((float *)tr, tr_count, grid_comm);
    };
#if HAVE_ASYNC_ALLREDUCE
    auto ireduce_tr = [&](KpointType *tr, MPI_Request *req) {
        MPI_Iallreduce(MPI_IN_PLACE, tr, (int)tr_count, dbl_reduce ? MPI_DOUBLE : MPI_FLOAT, MPI_SUM, grid_comm, req);
    };
#endif

    // Hij is symmetric or Hermetian so pack into triangular array for reduction call. Use Bij for scratch space
    pack_tr(Hij.data(), Bij.data());

    // Save diagonal elements
    for(int i=0;i < nstates;i++) D[i] = Hij[i*nstates + i];

#if HAVE_ASYNC_ALLREDUCE
    // Asynchronously reduce it
    MPI_Request MPI_reqHij;
    MPI_Request MPI_reqSij;
    if(ct.use_async_allreduce)
        ireduce_tr(Bij.data(), &MPI_reqHij);
    else
        reduce_tr(Bij.data());
#else
    reduce_tr(Bij.data());
#endif

    // Compute S matrix
    if(ct.norm_conserving_pp && ct.is_gamma)
    {
        rmg::syrkx("L", "T", nstates, pbasis_noncoll, alphavel, psi_d, pbasis_noncoll,  psi_d, pbasis_noncoll, beta, Sij.data(), nstates);
    }
    else
    {
        rmg::gemm (trans_a, trans_n, nstates, nstates, pbasis_noncoll, alphavel, psi_d, pbasis_noncoll, ns, pbasis_noncoll, beta, Sij.data(), nstates);
    }

    // Save diagonal elements
    for(int i=0;i < nstates;i++) D[i+nstates] = Sij[i*nstates + i];

    // Sij is symmetric or Hermetian so pack into triangular array for reduction call. Use gmatrix for scratch space
    pack_tr(Sij.data(), gmatrix.data());

#if HAVE_ASYNC_ALLREDUCE
    // Asynchronously reduce Sij request
    if(ct.use_async_allreduce)
        ireduce_tr(gmatrix.data(), &MPI_reqSij);
    else
        reduce_tr(gmatrix.data());
#else
    reduce_tr(gmatrix.data());
#endif


#if HAVE_ASYNC_ALLREDUCE
    // Wait for S request to finish and when done store copy in Sij
    if(ct.use_async_allreduce) MPI_Wait(&MPI_reqHij, MPI_STATUS_IGNORE);
    if(ct.use_async_allreduce) MPI_Wait(&MPI_reqSij, MPI_STATUS_IGNORE);
#endif

    unpack_tr(Hij.data(), Bij.data());
    unpack_tr(Sij.data(), gmatrix.data());

    // Reduce diagonal elements in double precision
    MPI_Allreduce(MPI_IN_PLACE, (double *)D, 2 * nstates * factor, MPI_DOUBLE, MPI_SUM, grid_comm);
    for(int i=0;i < nstates;i++)
    {
        Hij[i*nstates + i] = D[i];
        //if( ct.scf_steps == (ct.max_scf_steps-1))
        //    Hij[i*nstates + i] = D[i] + sp->vnuc_correction + sp->vxc_correction + sp->vh_correction;
    }
    for(int i=0;i < nstates;i++) Sij[i*nstates + i] = D[i+nstates];

    // Fill in upper triangle of S
    Scalapack::FillUpper(Sij.data(), nstates);
    delete(RT1);

    // Dispatch to correct subroutine, eigs will hold eigenvalues on return and gmatrix will hold the eigenvectors.
    // The eigenvectors may be stored in row-major or column-major format depending on the type of diagonaliztion method
    // used. This is handled during the rotation of the orbitals by trans_b which is set by the driver routine.
    RT1 = new RmgTimer("4-Diagonalization: Eigensolver");
    char *trans_b = "n";
    switch(subdiag_driver) {

        case SUBDIAG_LAPACK:
            trans_b = Subdiag_Lapack (this, Hij.data(), Bij.data(), Sij.data(), eigs, gmatrix.data());
            break;
#if MAGMA_LIBS
        case SUBDIAG_MAGMA:
            trans_b = Subdiag_Magma (this, Hij.data(), Bij.data(), Sij.data(), eigs, gmatrix.data());
            break;
#endif
#if CUDA_ENABLED
        case SUBDIAG_CUSOLVER:
            trans_b = Subdiag_Cusolver (this, Hij.data(), Bij.data(), Sij.data(), eigs, gmatrix.data());
            break;
#endif
#if HIP_ENABLED
        case SUBDIAG_ROCSOLVER:
            trans_b = Subdiag_Rocsolver (this, Hij.data(), Bij.data(), Sij.data(), eigs, gmatrix.data());
            break;
#endif
        default:
            rmg::error("Invalid subdiag_driver type");

    } // end switch
    delete(RT1);

    // The serial eigensolvers above run on one rank per host and only broadcast within that host
    // (pct.local_comm), so with more than one host each host computes its own eigenvectors. Threaded
    // LAPACK, GPU solvers and MPI reductions need not give bitwise identical results on different hosts,
    // and within a degenerate group of states a tiny difference can select a completely different set
    // of eigenvectors. Every host would then rotate its part of the grid differently. Broadcast the
    // result of grid rank 0 to the whole grid communicator so every rank applies the same rotation.
    // RMG_SUBDIAG_GRID_BCAST=0 turns this off and =1 forces it on a single host.
    {
        static const int grid_bcast_env = [](){ const char *e = std::getenv("RMG_SUBDIAG_GRID_BCAST");
                                                return e ? std::atoi(e) : -1; }();
        bool grid_bcast = (pct.total_hosts > 1);
        if(grid_bcast_env == 0) grid_bcast = false;
        if(grid_bcast_env > 0) grid_bcast = true;
        if(grid_bcast)
        {
            RmgTimer RTB("4-Diagonalization: Eigensolver: grid bcast");
            MPI_Bcast(gmatrix.data(), factor * nstates * nstates, MPI_DOUBLE, 0, grid_comm);
            MPI_Bcast(eigs, nstates, MPI_DOUBLE, 0, grid_comm);
        }
    }

    // If subspace diagonalization is used every step, use eigenvalues obtained here 
    // as the correct eigenvalues
    if (ct.diag == 1) {
        for (int st1 = 0; st1 < nstates; st1++) {
            Kstates[st1].eig[0] = eigs[st1];
        }
    }
    // Eigenvalues of the last diagonalization (sorted, the same on every rank): BlockDiag splits on these.
    for (int st1 = 0; st1 < nstates; st1++) Kstates[st1].oldeig[0] = eigs[st1];

    // Update the orbitals
    RT1 = new RmgTimer("4-Diagonalization: Update orbitals");

    rmg::gemm(trans_n, trans_b, pbasis_noncoll, nstates, nstates, alpha, 
            psi_d, pbasis_noncoll, gmatrix.data(), nstates, beta, tmp_arrayT, pbasis_noncoll);

    // And finally copy them back
    size_t istart = 0;
    size_t tlen = (size_t)nstates * (size_t)pbasis_noncoll * sizeof(KpointType); 
    if(Verify ("freeze_occupied", true, ControlMap))
    {
        for(int istate = 0;istate < nstates;istate++)
        {
            if(Kstates[istate].occupation[0] > 1.0e-10) highest_occupied = istate;
        }
        istart = (size_t)(highest_occupied + 1)*(size_t)pbasis_noncoll;
        tlen = (size_t)nstates * (size_t)pbasis_noncoll - (size_t)(highest_occupied + 1) * (size_t)pbasis_noncoll;
    }

    // And finally make sure they follow the same sign convention when using hybrid XC
    // Optimize this for GPUs!
    if(ct.xc_is_hybrid)
    {
        for(int istate=0;istate < nstates;istate++)
        {
            if(std::real(gmatrix[istate*nstates + istate]) < 0.0)
            {
                for(int idx=0;idx < pbasis_noncoll;idx++) Kstates[istate].psi[idx] = -Kstates[istate].psi[idx];
            }
        }
    }

    memcpy(&orbital_storage[istart], &tmp_arrayT[istart], tlen);

    // Rotate EXX (slot vectors only: the ACE operator does not follow the orbitals)
    if(ct.xc_is_hybrid && Functional::is_exx_active() && !ct.exx_ace_active)
    {
        tlen = nstates * pbasis_noncoll * sizeof(KpointType);
        rmg::gemm(trans_n, trans_b, pbasis_noncoll, nstates, nstates, alpha, 
                this->vexx, pbasis_noncoll, gmatrix.data(), nstates, beta, tmp_arrayT, pbasis_noncoll);
        memcpy(this->vexx, tmp_arrayT, tlen);
    }

    delete(RT1);

    delete [] D;

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
#if HIP_ENABLED || CUDA_ENABLED
    gpuFree(psi_d);
#endif
    gpuFreeHost(eigs);
#else
    delete [] eigs;
#endif

}

