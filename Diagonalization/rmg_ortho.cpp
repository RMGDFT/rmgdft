/*
 *
 * Copyright 2025 The RMG Project Developers. See the COPYRIGHT file 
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

#include "rmg_ortho.h"
#include "transition.h"
#include "RmgMatrix.h"
#include "rmg_hvector.h"
#include "rmg_dvector.h"
#include "rmg_dev_allocate.h"
#include "Subdiag.h"
#include "blacs.h"


#if SYCL_ENABLED
    #include <sycl/sycl.hpp>
    #include "GpuAlloc.h"

#endif

// SYCL builds take the LAPACK prototypes from mkl.h (complex arguments as std::complex<double>),
// the others from blas.h (complex arguments as double).
#if SYCL_ENABLED
#define RMG_ZHEEVD_PTR(p) ((std::complex<double> *)(p))
#else
#define RMG_ZHEEVD_PTR(p) ((double *)(p))
#endif

// Gram-Schmidt ortho for extra eigenvectors in Davidson solver.
// nbase: number of wavefunctions alreadt orthogonalized
// notcon: number of extra wavefunctions 
// psi: first nbase*this->pbasis will not be changed.
//      next notcon * this->pbasis will be orthogonalized. 
// only work for norm-conserving
// mat: matrix to hold <Psi|psi>, need to be allocated nbase * notconv at least
//


namespace rmg
{
template ortho<double>::ortho(int, int);
template ortho<std::complex<double>>::ortho(int, int);
template ortho<double>::~ortho(void);
template ortho<std::complex<double>>::~ortho(void);
template void ortho<double>::orthogonalize(int, int, double *, bool);
template void ortho<std::complex<double>>::orthogonalize(int, int, std::complex<double>*, bool);
template void ortho<double>::orthogonalize_lowdin(double *, int);
template void ortho<std::complex<double>>::orthogonalize_lowdin(std::complex<double>*, int);
template void ortho<double>::orthogonalize_scalapack(int, double *);
template void ortho<std::complex<double>>::orthogonalize_scalapack(int, std::complex<double>*);


template <class T> ortho<T>::ortho(int max_states_in, int pbasis_in)
{
    if(!ct.norm_conserving_pp) return;
    this->max_states = max_states_in;
    this->pbasis = pbasis_in; 
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    size_t dfactor = 1;
    if(ct.kohn_sham_solver == DAVIDSON_SOLVER) dfactor = (size_t)ct.davidx;
#if HIP_ENABLED || CUDA_ENABLED
    rmg_device_pool->malloc(&this->psi_d, dfactor*(size_t)this->max_states*(size_t)this->pbasis);
#elif SYCL_ENABLED
    gpuMalloc((void **)&this->psi_d, dfactor*(size_t)this->max_states*(size_t)this->pbasis*sizeof(T));
#endif
#endif
}

template <class T> ortho<T>::~ortho(void)
{
    if(!ct.norm_conserving_pp) return;
#if HIP_ENABLED || CUDA_ENABLED
    rmg::sync_device();
    rmg_device_pool->free(this->psi_d);
#elif SYCL_ENABLED
    gpuFree(this->psi_d);
#endif
}

template <class T> void ortho<T>::orthogonalize(int nbase, int notcon, T *psi, bool dostage2)
{
    if(!ct.norm_conserving_pp) return;

    RmgTimer RT0("MgridOrtho:");
    char *trans_t = "t";
    char *trans_n = "n";
    char *trans_c = "c";
    char *trans_a = trans_t;
    int factor = 1;
    if(typeid(T) == typeid(std::complex<double>)) {
        trans_a = trans_c;
        factor = 2;
    }

    size_t tlength = ((notcon + 2) * notcon / 2);
    size_t alloc = std::max((size_t)notcon*(size_t)nbase, (size_t)notcon*(size_t)notcon);
#if GPU_AWARE_MPI
    rmg::dvector<float> fmatrix(factor*alloc);
    rmg::dvector<T> gmatrix(alloc + tlength + 8192);
    T *mat = gmatrix.data();
#else
    rmg::hvector<float> fmatrix(factor*alloc);
    rmg::hvector<T> gmatrix(alloc + tlength + 8192);
    T *mat = gmatrix.data();
#endif

    double vel = Rmg_L.get_omega() /
        ((double)((size_t)Rmg_G->get_NX_GRID(1) * (size_t)Rmg_G->get_NY_GRID(1) * (size_t)Rmg_G->get_NZ_GRID(1)));
    T alphavel(vel);

    T zero(0.0);
    T one(1.0);
    T mone(-1.0);

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    T *psi_extra = &this->psi_d[nbase * this->pbasis];
    gpuMemcpy(this->psi_d, psi,
            (size_t)(notcon + nbase) * (size_t)this->pbasis * sizeof(T), gpuMemcpyHostToDevice);
#else
    T *psi_extra = &psi[nbase * this->pbasis];
    this->psi_d = psi;
#endif

    rmg::sync_device();
    if(nbase > 0)
    {
        RmgTimer RT("MgridOrtho: 1st stage");
        // ortho to the first nbase states
        RmgTimer *RT1 = new RmgTimer("MgridOrtho: 1st stage gemm");
        rmg::gemm(trans_a, trans_n, nbase, notcon, this->pbasis, alphavel, this->psi_d, this->pbasis, psi_extra, this->pbasis, zero, mat, nbase);
        rmg::sync_device();
        delete RT1;

        RT1 = new RmgTimer("MgridOrtho: 1st stage allreduce");
        size_t stop = (size_t)notcon * size_t(nbase);
        if constexpr (std::is_same_v<T, double>)
        {
#if GPU_AWARE_MPI
            gpu_copy_and_convert(mat, fmatrix.data(), stop);
            rmg::sync_device();
            rmg::block_allreduce(fmatrix.data(), stop, pct.grid_comm);
            rmg::sync_device();
            gpu_copy_and_convert(fmatrix.data(), mat, stop);
#else
            for(size_t i=0;i < stop;i++) fmatrix[i] = mat[i];
            rmg::block_allreduce(fmatrix.data(), stop, pct.grid_comm);
            for(size_t i=0;i < stop;i++) mat[i] = fmatrix[i];
#endif
        }
        if constexpr (std::is_same_v<T, std::complex<double>>)
        {
            rmg::block_allreduce(mat, stop, pct.grid_comm);
        }
        delete RT1;
        rmg::sync_device();
        RT1 = new RmgTimer("MgridOrtho: 1st stage update");
        rmg::gemm(trans_n, trans_n, this->pbasis, notcon, nbase, mone, this->psi_d, this->pbasis, mat, nbase, one, psi_extra, this->pbasis);
        rmg::sync_device();
        delete RT1;
    }
    rmg::sync_device();

    if(!dostage2)
    {
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
        gpuMemcpy(&psi[nbase * this->pbasis], psi_extra,
                (size_t)notcon * (size_t)this->pbasis * sizeof(T), gpuMemcpyDeviceToHost);
#endif
        return;
    }

    if(1)
    {
        RmgTimer *RT1 = new RmgTimer("MgridOrtho: 2nd stage");
        RmgTimer *RT2 = new RmgTimer("MgridOrtho: 2nd stage overlaps");
#if HIP_ENABLED || CUDA_ENABLED
        T *mat_d;
        rmg_device_pool->malloc(&mat_d, (size_t)notcon * (size_t)notcon);
#elif SYCL_ENABLED
        T *mat_d;
        gpuMalloc((void **)&mat_d, (size_t)notcon * (size_t)notcon * sizeof(T));
#else   
        T *mat_d = mat;
#endif
        char *transt = "t";
        char *uplo = "u";
        char *diag = "N";
        char *side = "R";

        if constexpr (std::is_same_v<T, double>)
        {
            rmg::syrk( uplo, transt, notcon, this->pbasis, one, psi_extra, this->pbasis,
                    zero, mat, notcon);
        }
        if constexpr (std::is_same_v<T, std::complex<double>>)
        {
            rmg::gemm(trans_a, trans_n, notcon, notcon, this->pbasis, one, psi_extra,
                    this->pbasis, psi_extra, this->pbasis, zero, mat, notcon);
        }
        rmg::sync_device();
        delete RT2;

        /* get the global part */
        RT2 = new RmgTimer("MgridOrtho: 2nd stage allreduce");
        int length = (notcon + 2) * notcon / 2;

        if constexpr (std::is_same_v<T, double>)
        {
#if GPU_AWARE_MPI
            rmg::dvector<T> D(notcon);
            //rmg::sync_device();
            gpu_pack_diagonal(mat, D.data(), notcon);
            rmg::block_allreduce(D.data(), notcon, pct.grid_comm);
            gpuPackSqToUpTr(mat, fmatrix.data(), notcon);
            rmg::block_allreduce(fmatrix.data(), length, pct.grid_comm);
            gpuUnPackTrToSq(mat, fmatrix.data(), notcon);
            gpu_scatter_diagonal(mat, D.data(), notcon);
#else
            rmg::hvector<T> D(notcon);
            for(int i=0;i < notcon;i++) D[i] = mat[i + i*notcon];
            rmg::block_allreduce(D.data(), notcon, pct.grid_comm);
            PackSqToTr("U", notcon, mat, notcon, (float *)fmatrix.data());
            rmg::block_allreduce(fmatrix.data(), length, pct.grid_comm);
            UnPackSqToTr("U", notcon, mat, notcon, fmatrix.data());
            for(int i=0;i < notcon;i++) mat[i + i*notcon] = D[i];
#endif
        }
        if constexpr (std::is_same_v<T, std::complex<double>>)
        {
            rmg::block_allreduce(mat, notcon*notcon, pct.grid_comm);
        }
        rmg::sync_device();
        delete RT2;

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
        RT2 = new RmgTimer("MgridOrtho: 2nd stage memcpy");
        gpuMemcpy(mat_d, mat,
                (size_t)notcon * (size_t)notcon * sizeof(T), gpuMemcpyDefault);
        rmg::sync_device();
        delete RT2;
#endif

        /* compute the cholesky factor of the overlap matrix then subtract off projections */
        rmg::sync_device();
        RT2 = new RmgTimer("MgridOrtho: 2nd stage cholesky");
        int info, info_trtri;
        T inv_vel(1.0/sqrt(vel));
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
        rmg::potrf(uplo, notcon, mat_d, notcon, &info);
#else
        rmg::potrf(uplo, notcon, mat_d, notcon, &info, pct.grid_comm);
#endif
        rmg::sync_device();
        delete RT2;
        RT2 = new RmgTimer("MgridOrtho: 2nd stage inverse");
        rmg::trtri(uplo, diag, notcon, mat_d, notcon, &info_trtri);
        rmg::sync_device();
        delete RT2;
        RT2 = new RmgTimer("MgridOrtho: 2nd stage update");
        rmg::trmm(side, uplo, "N", diag, this->pbasis, notcon, inv_vel, mat_d, notcon, psi_extra, this->pbasis);
        rmg::sync_device();
        delete RT2;
        if (info != 0)
            throw RmgFatalException() << "Error in " << __FILE__ << " at line " << __LINE__ << ". Matrix not positive definite or argument error. Terminating.\n";

        if (info_trtri != 0)
            throw RmgFatalException() << "Error in " << __FILE__ << " at line " << __LINE__ << "info = " <<info << ". tritri problem.\n";
        delete RT1;

#if HIP_ENABLED || CUDA_ENABLED
    rmg_device_pool->free(mat_d);
#if GPU_AWARE_MPI
    //gpuFree(mat);
#endif
#elif SYCL_ENABLED
    gpuFree(mat_d);
#endif
    }
    else
    {
        orthogonalize_scalapack(notcon, psi_extra);
    }
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    gpuMemcpy(&psi[nbase * this->pbasis], psi_extra,
            (size_t)notcon * (size_t)this->pbasis * sizeof(T), gpuMemcpyDeviceToHost);
#endif
    rmg::sync_device();
}


template <class T> void ortho<T>::orthogonalize_lowdin(T *psi, int nstates)
{
    if(!ct.norm_conserving_pp) return;

    if (nstates <= 0) return;

    double vel = Rmg_L.get_omega() /
        ((double)((size_t)Rmg_G->get_NX_GRID(1) * (size_t)Rmg_G->get_NY_GRID(1) * (size_t)Rmg_G->get_NZ_GRID(1)));

    char *trans_n = "n";
    char *trans_t = "t";
    char *trans_c = "c";
    char *trans_a = std::is_same_v<T, std::complex<double>> ? trans_c : trans_t;

    T zero(0.0), one(1.0), alphavel(vel);
    size_t msize  = static_cast<size_t>(nstates) * nstates;
    size_t wfsize = static_cast<size_t>(pbasis) * nstates;

    std::vector<T> O_h(msize, zero);
    std::vector<T> U_scaled(msize, zero);
    std::vector<T> X_h(msize, zero);
    std::vector<double> evals(nstates, 0.0);

#if HIP_ENABLED || CUDA_ENABLED
    T *psi_d, *psi_tmp_d, *U_d, *O_d, *X_d;
    rmg_device_pool->malloc(&psi_d, wfsize);
    rmg_device_pool->malloc(&psi_tmp_d, wfsize);
    rmg_device_pool->malloc(&U_d, msize);
    rmg_device_pool->malloc(&O_d, msize);
    rmg_device_pool->malloc(&X_d, msize);
    gpuMemcpy(psi_d, psi, wfsize * sizeof(T), gpuMemcpyHostToDevice);
#elif SYCL_ENABLED
    T *psi_d, *psi_tmp_d, *U_d, *O_d, *X_d;
    gpuMalloc((void **)&psi_d, wfsize * sizeof(T));
    gpuMalloc((void **)&psi_tmp_d, wfsize * sizeof(T));
    gpuMalloc((void **)&U_d, msize * sizeof(T));
    gpuMalloc((void **)&O_d, msize * sizeof(T));
    gpuMalloc((void **)&X_d, msize * sizeof(T));
    gpuMemcpy(psi_d, psi, wfsize * sizeof(T), gpuMemcpyHostToDevice);
#else
    T *psi_d = psi;
    std::vector<T> psi_tmp_h(wfsize);
    T *psi_tmp_d = psi_tmp_h.data();
    T *U_d = U_scaled.data();
    T *O_d = O_h.data();
    T *X_d = X_h.data();
#endif

    // 1. Compute local overlap matrix O = psi^H * psi * vel
    rmg::gemm(trans_a, trans_n, nstates, nstates, pbasis, alphavel,
              psi_d, pbasis, psi_d, pbasis, zero, O_d, nstates);
    rmg::sync_device();

#if (HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED) && !GPU_AWARE_MPI
    gpuMemcpy(O_h.data(), O_d, msize * sizeof(T), gpuMemcpyDeviceToHost);
    rmg::sync_device();
    rmg::block_allreduce(O_h.data(), msize, pct.grid_comm);
#else
    rmg::block_allreduce(O_d, msize, pct.grid_comm);
    rmg::sync_device();
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    gpuMemcpy(O_h.data(), O_d, msize * sizeof(T), gpuMemcpyDeviceToHost);
    rmg::sync_device();
#endif
#endif

    // 2. Eigendecomposition on host: O_h = U * diag(evals) * U^H
    // (O_h is overwritten with eigenvectors U)
    int info = 0, lwork = -1, liwork = -1, iwork_query = 0;
    if constexpr (std::is_same_v<T, double>) {
        double work_query = 0.0;
        dsyevd("V", "L", &nstates, O_h.data(), &nstates, evals.data(),
               &work_query, &lwork, &iwork_query, &liwork, &info);
        lwork  = static_cast<int>(work_query);
        liwork = iwork_query;
        std::vector<double> work(lwork);
        std::vector<int> iwork(liwork);
        dsyevd("V", "U", &nstates, O_h.data(), &nstates, evals.data(),
               work.data(), &lwork, iwork.data(), &liwork, &info);
        MPI_Bcast((double *)O_h.data(), nstates*nstates, MPI_DOUBLE, 0, pct.grid_comm);
    } else {
        int lrwork = -1;
        std::complex<double> work_query(0.0);
        double rwork_query = 0.0;
        zheevd("V", "U", &nstates, RMG_ZHEEVD_PTR(O_h.data()), &nstates, evals.data(),
               RMG_ZHEEVD_PTR(&work_query), &lwork, &rwork_query, &lrwork, &iwork_query, &liwork, &info);
        lwork  = static_cast<int>(work_query.real());
        lrwork = static_cast<int>(rwork_query);
        liwork = iwork_query;
        std::vector<std::complex<double>> work(lwork);
        std::vector<double> rwork(lrwork);
        std::vector<int> iwork(liwork);
        zheevd("V", "U", &nstates, RMG_ZHEEVD_PTR(O_h.data()), &nstates, evals.data(),
               RMG_ZHEEVD_PTR(work.data()), &lwork, rwork.data(), &lrwork, iwork.data(), &liwork, &info);
        MPI_Bcast((double *)O_h.data(), 2*nstates*nstates, MPI_DOUBLE, 0, pct.grid_comm);
    }

    if (info != 0) {
        throw RmgFatalException() << "Error in " << __FILE__ << " at line " << __LINE__
                                  << ". dsyevd/zheevd failed with info = " << info << "\n";
    }

    // 3. Scale columns of U by 1 / sqrt(lambda_i): U_scaled = U * Lambda^(-1/2)
    const double eig_tol = 1.0e-14;
    for (int j = 0; j < nstates; ++j) {
        double inv_sqrt_ev = (evals[j] > eig_tol) ? (1.0 / std::sqrt(evals[j])) : 0.0;
        T scale(inv_sqrt_ev);
        for (int i = 0; i < nstates; ++i) {
            U_scaled[static_cast<size_t>(j) * nstates + i] =
                O_h[static_cast<size_t>(j) * nstates + i] * scale;
        }
    }

    // 4. Reconstruct O^(-1/2) = U_scaled * U^H
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    gpuMemcpy(O_d, O_h.data(), msize * sizeof(T), gpuMemcpyHostToDevice);
    gpuMemcpy(U_d, U_scaled.data(), msize * sizeof(T), gpuMemcpyHostToDevice);
    rmg::sync_device();
#endif
    rmg::gemm(trans_n, trans_a, nstates, nstates, nstates, one,
              U_d, nstates, O_d, nstates, zero, X_d, nstates);
    rmg::sync_device();

    // 5. Rotate wavefunctions: psi = psi * O^(-1/2)
    rmg::gemm(trans_n, trans_n, pbasis, nstates, nstates, one,
              psi_d, pbasis, X_d, nstates, zero, psi_tmp_d, pbasis);
    rmg::sync_device();

#if HIP_ENABLED || CUDA_ENABLED
    gpuMemcpy(psi, psi_tmp_d, wfsize * sizeof(T), gpuMemcpyDeviceToHost);
    rmg::sync_device();
    rmg_device_pool->free(X_d);
    rmg_device_pool->free(O_d);
    rmg_device_pool->free(U_d);
    rmg_device_pool->free(psi_tmp_d);
    rmg_device_pool->free(psi_d);
#elif SYCL_ENABLED
    gpuMemcpy(psi, psi_tmp_d, wfsize * sizeof(T), gpuMemcpyDeviceToHost);
    rmg::sync_device();
    gpuFree(X_d);
    gpuFree(O_d);
    gpuFree(U_d);
    gpuFree(psi_tmp_d);
    gpuFree(psi_d);
#else
    std::copy(psi_tmp_h.begin(), psi_tmp_h.end(), psi);
#endif

}

template <class T> void ortho<T>::orthogonalize_scalapack(int notcon, T *psi)
{
    if(!ct.norm_conserving_pp) return;

    RmgTimer *RT1 = new RmgTimer("MgridOrtho: 2nd stage");
    RmgTimer *RT2 = new RmgTimer("MgridOrtho: 2nd stage: overlaps");

    int scalapack_groups = 1;
    int last = 1;
    Scalapack  ScaL (scalapack_groups, pct.thisimg, ct.images_per_node, notcon,
            ct.scalapack_block_factor, last, pct.grid_comm);
    int Mdim = ScaL.GetDistMdim();
    int Ndim = ScaL.GetDistNdim();
    int *desca = ScaL.GetDistDesca();

    rmg::hvector<T> mat_g(notcon * notcon);
    T *ptr_null = NULL; 
    rmg::hvector<T> distSij(Mdim * Ndim);
    HS_Scalapack (notcon, this->pbasis, psi, psi, ptr_null, desca, distSij.data(), ptr_null, true);
    delete RT2;

    char *uplo = "u";
    char *diag = "N";

    /* compute the cholesky factor of the overlap matrix then subtract off projections */
    RT2 = new RmgTimer("MgridOrtho: 2nd stage: cholesky");
    int info, info_trtri;
    double vel = Rmg_L.get_omega() /
        ((double)((size_t)Rmg_G->get_NX_GRID(1) * (size_t)Rmg_G->get_NY_GRID(1) * (size_t)Rmg_G->get_NZ_GRID(1)));
    T inv_vel(1.0/sqrt(vel));
    rmg::printlog("\n vel %e  %e", vel, inv_vel);

    ScaL.CopyDistArrayToSquareMatrix(mat_g.data(), distSij.data(), notcon, desca);
    ScaL.Allreduce(MPI_IN_PLACE, mat_g.data(), notcon * notcon, MPI_DOUBLE, MPI_SUM);
    RT2 = new RmgTimer("MgridOrtho: 2nd stage: cholesky");
    int ione(1);
    if constexpr (std::is_same_v<T, double>)
    {
        pdpotrf(uplo, &notcon, distSij.data(),  &ione, &ione, desca,  &info);
        pdtrtri(uplo, diag, &notcon, distSij.data(), &ione, &ione, desca,  &info_trtri);

    }
    else if constexpr (std::is_same_v<T, std::complex<double>>)
    {
        pzpotrf(uplo, &notcon, distSij.data(),  &ione, &ione, desca,  &info);
        pztrtri(uplo, diag, &notcon, distSij.data(), &ione, &ione, desca,  &info_trtri);
    }
    else
    {
        rmg::error("wrong type");
    }
    delete RT2;

//    ScaL.CopyDistArrayToSquareMatrix(mat_g.data(), distSij.data(), notcon, desca);
//    ScaL.Allreduce(MPI_IN_PLACE, mat_g.data(), notcon * notcon, MPI_DOUBLE, MPI_SUM);
    RT2 = new RmgTimer("MgridOrtho: 2nd stage: update");
    int ictxt=desca[1], mb=desca[4], nb=desca[5], mxllda = desca[8];
    int mycol, myrow, nprow, npcol;
    Cblacs_gridinfo(ictxt, &nprow, &npcol, &myrow, &mycol);
    int izero(0);

    for(int i = 0; i < Mdim; i++)
    {
        for(int j = 0; j < Ndim; j++)
        {
            int i1 = i+1;
            int j1 = j+1;
            int i_glob = indxl2g(&i1, &mb, &myrow, &izero, &nprow);
            int j_glob = indxl2g(&j1, &nb, &mycol, &izero, &npcol);
            if(i_glob > j_glob) distSij[j *mxllda + i] = 0.0;

        }
    }

    //    for(int i = 0; i < notcon * notcon; i++) mat_g[i] /= inv_vel;
    //    for(int i = 0; i < notcon; i++)
    //        for(int j = i+1; j < notcon; j++) mat_g[i*notcon + j] = 0.0;

#if 0

#if HIP_ENABLED || CUDA_ENABLED
    T *mat_d;
    rmg_device_pool->malloc(&mat_d, (size_t)notcon * (size_t)notcon);
#elif SYCL_ENABLED
    T *mat_d;
    gpuMalloc((void **)&mat_d, (size_t)notcon * (size_t)notcon * sizeof(T));
#else   
    T *mat_d = mat_g.data();
#endif
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    gpuMemcpy(mat_d, mat_g.data(),
            (size_t)notcon * (size_t)notcon * sizeof(T), gpuMemcpyHostToDevice);
#endif
    RT2 = new RmgTimer("MgridOrtho: 2nd stage update");
    char *side = "R";
    rmg::trmm(side, uplo, "N", diag, this->pbasis, notcon, inv_vel, mat_d, notcon, psi, this->pbasis);
    delete RT2;
#if HIP_ENABLED || CUDA_ENABLED
    rmg_device_pool->free(mat_d);
#elif SYCL_ENABLED
    gpuFree(mat_d);
#endif
#endif
    //    ScaL.CopySquareMatrixToDistArray(mat_g.data(), distSij.data(), notcon, desca);
    T *matrix_diag = new T[notcon];
    T *new_psi;
#if HIP_ENABLED || CUDA_ENABLED
    rmg_device_pool->malloc(&new_psi, notcon*(size_t)this->pbasis);
#elif SYCL_ENABLED
    gpuMalloc((void **)&new_psi, notcon*(size_t)this->pbasis*sizeof(T));
#else
    new_psi = new T[(size_t)notcon * (size_t)this->pbasis];
#endif
    int dist_length = ScaL.GetDistMdim() * ScaL.GetDistNdim();

    PsiUpdate(notcon, pbasis, distSij.data(), dist_length, desca, psi, new_psi,  matrix_diag);

    size_t psi_size = notcon * this->pbasis * sizeof(T);
    RmgMemcpy(psi, new_psi, psi_size);

#if HIP_ENABLED || CUDA_ENABLED
    rmg::sync_device();
    rmg_device_pool->free(new_psi);
#elif SYCL_ENABLED
    gpuFree(new_psi);
#else
    delete [] new_psi;
#endif

    delete [] matrix_diag;
    delete RT2;
    delete RT1;

    if (info != 0)
        throw RmgFatalException() << "Error in " << __FILE__ << " at line " << __LINE__ << ". Matrix not positive definite or argument error. Terminating.\n";

    if (info_trtri != 0)
        throw RmgFatalException() << "Error in " << __FILE__ << " at line " << __LINE__ << "info = " <<info << ". tritri problem.\n";

}

}

