/*
 i
 * Copyright 2019 The RMG Project Developers. See the COPYRIGHT file 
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

#include <sys/mman.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <iterator>
#include <climits>
#include <cstring>
#include <algorithm>
#include <omp.h>

#include "WriteEshdf.h"


#include "const.h"
#include "Exxbase.h"
#include "RmgTimer.h"
#include "RmgException.h"
#include "rmg_gemm.h"
#include "transition.h"
#include "rmgtypedefs.h"
#include "pe_control.h"
#include "GpuAlloc.h"
#include "blas.h"
#include "HdfHelpers.h"
#include "Gpufuncs.h"
#include "rmg_reduce.h"
#include "rmg_ortho.h"
#include "ExxGpuGamma.h"
#include "ExxGpuKpoint.h"

using namespace hdfHelper;
// This class implements exact exchange for delocalized orbitals.
// The wavefunctions are stored in a single file and are not domain
// decomposed. The file name is given by wavefile_in which is
// mmapped to an array. We only access the array in read-only mode.

// The oneMKL/SYCL plane-wave FFT path in Misc/Pw.cpp is compiled out (#if 0), so on
// SYCL builds Pw runs FFTW on the host: no queues, no device buffers, and the in-place
// R2C layout is padded to global_dimz+2. The SYCL branches below assume a device FFT and
// must stay disabled until Pw.cpp enables one; otherwise they touch unallocated
// pwave->queues/dev_bufs and never apply the Coulomb kernel (wrong exchange, segfaults).
#ifndef RMG_SYCL_PW_FFT
#define RMG_SYCL_PW_FFT 0
#endif

std::vector<double> vxrms;

template void Exxbase<double>::PadR2C(double *psi_i, double *psi_j, float *padded);
template void Exxbase<std::complex<double>>::PadR2C(double *psi_i, double *psi_j, float *padded);
template <class T> void Exxbase<T>::PadR2C(double *psi_i, double *psi_j, float *padded)
{
#if SYCL_ENABLED && RMG_SYCL_PW_FFT
    int ystride = pwave->global_dimz;
#else
    int ystride = pwave->global_dimz + 2;
#endif
    int xstride = pwave->global_dimy*ystride;
    int ig=0;
    for(int ix=0;ix < pwave->global_dimx;ix++)
      for(int iy=0;iy < pwave->global_dimy;iy++)
        for(int iz=0;iz < pwave->global_dimz;iz++)
        {
            padded[ix*xstride + iy*ystride + iz] = (float)(psi_i[ig] * psi_j[ig]);
            ig++;
        }
}


template void Exxbase<double>::PadR2C(double *psi_i, double *psi_j, double *padded);
template void Exxbase<std::complex<double>>::PadR2C(double *psi_i, double *psi_j, double *padded);
template <class T> void Exxbase<T>::PadR2C(double *psi_i, double *psi_j, double *padded)
{
#if SYCL_ENABLED && RMG_SYCL_PW_FFT
    int ystride = pwave->global_dimz;
#else
    int ystride = pwave->global_dimz + 2;
#endif
    int xstride = pwave->global_dimy*ystride;
    int ig=0;
    for(int ix=0;ix < pwave->global_dimx;ix++)
      for(int iy=0;iy < pwave->global_dimy;iy++)
        for(int iz=0;iz < pwave->global_dimz;iz++)
        {
            padded[ix*xstride + iy*ystride + iz] = psi_i[ig] * psi_j[ig];
            ig++;
        }
}

template void Exxbase<double>::UnpadR2C(double *in, double *out);
template void Exxbase<double>::UnpadR2C(float *in, double *out);
template void Exxbase<double>::UnpadR2C(float *in, float *out);
template <class T> void Exxbase<T>::UnpadR2C(float *in, double *out)
{
#if SYCL_ENABLED && RMG_SYCL_PW_FFT
    int ystride = pwave->global_dimz;
#else
    int ystride = pwave->global_dimz + 2;
#endif
    int xstride = pwave->global_dimy*ystride;
    int ig=0;
    for(int ix=0;ix < pwave->global_dimx;ix++)
      for(int iy=0;iy < pwave->global_dimy;iy++)
        for(int iz=0;iz < pwave->global_dimz;iz++)
        {
            out[ig++] = (double)in[ix*xstride + iy*ystride + iz];
        }
}

template void Exxbase<double>::UnpadR2C_Accumulate(double *in, double *psi_j, double *vg, double scale);
template void Exxbase<double>::UnpadR2C_Accumulate(float *in, double *psi_j, double *vg, double scale);
template <class T> void Exxbase<T>::UnpadR2C_Accumulate(float *in, double *psi_j, double *vg, double scale)
{
#if SYCL_ENABLED && RMG_SYCL_PW_FFT
    int ystride = pwave->global_dimz;
#else
    int ystride = pwave->global_dimz + 2;
#endif
    int xstride = pwave->global_dimy*ystride;
    int ig=0;
    for(int ix=0;ix < pwave->global_dimx;ix++)
      for(int iy=0;iy < pwave->global_dimy;iy++)
        for(int iz=0;iz < pwave->global_dimz;iz++)
        {
            vg[ig] += scale * psi_j[ig] * (double)in[ix*xstride + iy*ystride + iz];
            ig++;
        }
}

template <class T> void Exxbase<T>::UnpadR2C_Accumulate(double *in, double *psi_j, double *vg, double scale)
{
#if SYCL_ENABLED && RMG_SYCL_PW_FFT
    int ystride = pwave->global_dimz;
#else
    int ystride = pwave->global_dimz + 2;
#endif
    int xstride = pwave->global_dimy*ystride;
    int ig=0;
    for(int ix=0;ix < pwave->global_dimx;ix++)
      for(int iy=0;iy < pwave->global_dimy;iy++)
        for(int iz=0;iz < pwave->global_dimz;iz++)
        {
            vg[ig] += scale * psi_j[ig] * in[ix*xstride + iy*ystride + iz];
            ig++;
        }
}

template void Exxbase<std::complex<double>>::UnpadR2C(double *in, double *out);
template void Exxbase<std::complex<double>>::UnpadR2C(float *in, double *out);
template <class T> void Exxbase<T>::UnpadR2C(double *in, double *out)
{
#if SYCL_ENABLED && RMG_SYCL_PW_FFT
    int ystride = pwave->global_dimz;
#else
    int ystride = pwave->global_dimz + 2;
#endif
    int xstride = pwave->global_dimy*ystride;
    int ig=0;
    for(int ix=0;ix < pwave->global_dimx;ix++)
      for(int iy=0;iy < pwave->global_dimy;iy++)
        for(int iz=0;iz < pwave->global_dimz;iz++)
        {
            out[ig++] = in[ix*xstride + iy*ystride + iz];
        }
}

template <class T> void Exxbase<T>::UnpadR2C(float *in, float *out)
{
#if SYCL_ENABLED && RMG_SYCL_PW_FFT
    int ystride = pwave->global_dimz;
#else
    int ystride = pwave->global_dimz + 2;
#endif
    int xstride = pwave->global_dimy*ystride;
    int ig=0;
    for(int ix=0;ix < pwave->global_dimx;ix++)
      for(int iy=0;iy < pwave->global_dimy;iy++)
        for(int iz=0;iz < pwave->global_dimz;iz++)
        {
            out[ig++] = (double)in[ix*xstride + iy*ystride + iz];
        }
}



using namespace std;
//using namespace hdfHelper;

template Exxbase<double>::Exxbase(rmg::grid &, rmg::grid &, Lattice &, const std::string &, int, double *, double *, int);
template Exxbase<std::complex<double>>::Exxbase(rmg::grid &, rmg::grid &, Lattice &, const std::string &, int, double *, std::complex<double> *, int );

template Exxbase<double>::~Exxbase(void);
template Exxbase<std::complex<double>>::~Exxbase(void);

template <class T> Exxbase<T>::Exxbase (
        rmg::grid &G_in,
        rmg::grid &G_h_in,
        Lattice &L_in,
        const std::string &wavefile_in,
        int nstates_in,
        double *occ_in,
        T *psi_in, int mode_in) : G(G_in), G_h(G_h_in), L(L_in), wavefile(wavefile_in), nstates(nstates_in), init_occ(occ_in), psi(psi_in), mode(mode_in)
{
vxrms.resize(nstates_in);
    RmgTimer RTF("5-Functional");   // exchange counts in the Functional total
    RmgTimer RT0("5-Functional: Exx init");
    for(int st=0;st < nstates;st++) occ.push_back(init_occ[st]);
    // Until SetOccupations is called every k-point uses the occupations passed in.
    occ_k.resize((size_t)ct.num_kpts * (size_t)nstates);
    for(int kpt=0;kpt < ct.num_kpts;kpt++)
        for(int st=0;st < nstates;st++) occ_k[(size_t)kpt*nstates + st] = init_occ[st];

    if(ct.qpoint_mesh[0] <= 0 || ct.qpoint_mesh[1] <= 0 || ct.qpoint_mesh[2] <=0)
    {
        ct.qpoint_mesh[0] = ct.kpoint_mesh[0];
        ct.qpoint_mesh[1] = ct.kpoint_mesh[1];
        ct.qpoint_mesh[2] = ct.kpoint_mesh[2];
    }
    num_q = ct.klist.num_k_all;
    if(!ct.is_gamma && (ct.qpoint_mesh[0] != ct.kpoint_mesh[0] ||
                        ct.qpoint_mesh[1] != ct.kpoint_mesh[1] ||
                        ct.qpoint_mesh[2] != ct.kpoint_mesh[2]))
    {
        for(int d=0;d < 3;d++)
        {
            if(ct.kpoint_mesh[d] % ct.qpoint_mesh[d])
                throw RmgFatalException() << "exx_qpoint_mesh " << ct.qpoint_mesh[0] << " " << ct.qpoint_mesh[1] << " "
                    << ct.qpoint_mesh[2] << " must divide kpoint_mesh " << ct.kpoint_mesh[0] << " "
                    << ct.kpoint_mesh[1] << " " << ct.kpoint_mesh[2] << "\n";
        }
        subsample_q = true;
        num_q = ct.qpoint_mesh[0] * ct.qpoint_mesh[1] * ct.qpoint_mesh[2];
    }

    tpiba = 2.0 * PI / L.celldm[0];
    tpiba2 = tpiba * tpiba;
    alpha = L.get_omega() / ((double)(G.get_NX_GRID(1) * G.get_NY_GRID(1) * G.get_NZ_GRID(1)));
    pbasis = G.get_P0_BASIS(1);

    if(mode == EXX_DIST_FFT) 
    {
        if(!ct.is_gamma) 
            throw RmgFatalException() << "EXX_DIST_FFT mode is only for Gamma point  \n";

        pbasis_h = G_h.get_P0_BASIS(1);
        pwave = coarse_pwaves;
        pwave_h = half_pwaves;
        psi_s = psi;
        LG = &G_in;
    }
    else
    {
        LG = new rmg::grid(G.get_NX_GRID(1), G.get_NY_GRID(1), G.get_NZ_GRID(1), 1, 1, 1, 0, 1);
        int rank = G.get_rank();
        MPI_Comm_split(G.comm, rank+1, rank, &lcomm);
        LG->set_rank(0, lcomm);
        pwave = new Pw(*LG, L, 1, false);
    }

    gfac = (double *)RmgMallocHost((size_t)pwave->pbasis*sizeof(double));
    gfac_packed = (double *)RmgMallocHost((size_t)pwave->global_basis_packed*sizeof(double));
    std::fill(gfac_packed, gfac_packed + pwave->global_basis_packed, 0.0);
#if CUDA_ENABLED || HIP_ENABLED || SYCL_ENABLED
    gpuMalloc((void **)&gfac_dev, pwave->pbasis*sizeof(double));
    gpuMalloc((void **)&gfac_dev_packed, pwave->global_basis_packed*sizeof(double));
#endif
    double kq[3] = {0.0, 0.0, 0.0};
    erfc_scrlen = Functional::get_screening_parameter_rmg();
    gau_scrlen = Functional::get_gau_parameter_rmg();
    // setup_exxdiv() needs the screening type, which setup_gfac() used to set only after it.
    // With the ERFC default an unscreened hybrid (PBE0, B3LYP) took the erfc branch with
    // erfc_scrlen=0 and, without gamma extrapolation, divided by zero.
    scr_type = NO_SCREENING;
    if(std::abs(erfc_scrlen) > 1.0e-5) scr_type = ERFC_SCREENING;
    if(std::abs(gau_scrlen) > 1.0e-5) scr_type = GAU_SCREENING;
    setup_exxdiv();
    setup_gfac(kq);
#if SYCL_ENABLED
    if(mode != EXX_DIST_FFT) setup_sycl_fft();
#endif

    int npes = G.get_NPES();
    int my_rank = G.get_rank();
    dimsx.resize(npes, 0);
    dimsy.resize(npes, 0);
    dimsz.resize(npes, 0);

    // Need to know these on other nodes
    dimsx[my_rank] = G.get_PX0_GRID(1);
    dimsy[my_rank] = G.get_PY0_GRID(1);
    dimsz[my_rank] = G.get_PZ0_GRID(1);
    MPI_Allreduce(MPI_IN_PLACE, dimsx.data(), npes, MPI_INT, MPI_SUM, G.comm);
    MPI_Allreduce(MPI_IN_PLACE, dimsy.data(), npes, MPI_INT, MPI_SUM, G.comm);
    MPI_Allreduce(MPI_IN_PLACE, dimsz.data(), npes, MPI_INT, MPI_SUM, G.comm);

    int xoffset, yoffset, zoffset;
    xoffsets.resize(npes, 0);
    yoffsets.resize(npes, 0);
    zoffsets.resize(npes, 0);
    G.find_node_offsets(G.get_rank(), G.get_NX_GRID(1), G.get_NY_GRID(1), G.get_NZ_GRID(1), &xoffset, &yoffset, &zoffset);
    xoffsets[my_rank] = xoffset;
    yoffsets[my_rank] = yoffset;
    zoffsets[my_rank] = zoffset;
    MPI_Allreduce(MPI_IN_PLACE, xoffsets.data(), npes, MPI_INT, MPI_SUM, G.comm);
    MPI_Allreduce(MPI_IN_PLACE, yoffsets.data(), npes, MPI_INT, MPI_SUM, G.comm);
    MPI_Allreduce(MPI_IN_PLACE, zoffsets.data(), npes, MPI_INT, MPI_SUM, G.comm);

    recvcounts.resize(npes, 0);
    recvcounts[my_rank] = pbasis;
    MPI_Allreduce(MPI_IN_PLACE, recvcounts.data(), npes, MPI_INT, MPI_SUM, G.comm);

    recvoffsets.resize(npes, 0);
    irecvoffsets.resize(npes, 0);

    for(int idx=1;idx < npes;idx++) recvoffsets[idx] = recvoffsets[idx-1] + (size_t)recvcounts[idx-1];
    for(int idx=1;idx < npes;idx++) irecvoffsets[idx] = irecvoffsets[idx-1] + recvcounts[idx-1];

    vexx_RMS.resize(ct.max_exx_steps, 0.0);
    nstates_occ = 0;
    for(int st=0;st < nstates;st++) if(occ[st] > 1.0e-6) nstates_occ++;
}

// occ_all holds the occupations of every k-point, indexed [global kpoint * nstates + state],
// and must be identical on all processes that share a k-point.
template void Exxbase<double>::SetOccupations(double *occ_all);
template void Exxbase<std::complex<double>>::SetOccupations(double *occ_all);
template <class T> void Exxbase<T>::SetOccupations(double *occ_all)
{
    for(size_t idx=0;idx < occ_k.size();idx++) occ_k[idx] = occ_all[idx];
    for(int st=0;st < nstates;st++) occ[st] = occ_all[st];
}

// The constructor takes the screening of the current functional. The Hartree-Fock energy and the
// integrals written for QMCPACK need the bare Coulomb kernel even after a screened hybrid (HSE) SCF.
template void Exxbase<double>::UseBareCoulomb(void);
template void Exxbase<std::complex<double>>::UseBareCoulomb(void);
template <class T> void Exxbase<T>::UseBareCoulomb(void)
{
    erfc_scrlen = 0.0;
    gau_scrlen = 0.0;
    scr_type = NO_SCREENING;
    double kq[3] = {0.0, 0.0, 0.0};
    setup_exxdiv();
    setup_gfac(kq);
}


// Pair density psi_i * conj(psi_j) on n points, summed over the spinor components when there are
// several (ct.noncoll_factor of them, stored one after the other, n points each).
template <typename T, typename O> static inline void exx_pair_density(const T *psi_i, const T *psi_j, O *out, size_t n)
{
    const int ncomp = ct.noncoll_factor;
    for(size_t idx=0;idx < n;idx++)
    {
        auto v = psi_i[idx] * std::conj(psi_j[idx]);
        for(int ic = 1;ic < ncomp;ic++) v += psi_i[(size_t)ic*n + idx] * std::conj(psi_j[(size_t)ic*n + idx]);
        out[idx] = O(v);
    }
}

template void Exxbase<double>::fftpair(double *psi_i, double *psi_j, 
        std::complex<double> *p, double *coul_fac);
template void Exxbase<std::complex<double>>::fftpair(std::complex<double> *psi_i, 
        std::complex<double> *psi_j, std::complex<double> *p,double *coul_fac);
template <class T> void Exxbase<T>::fftpair(T *psi_i, T *psi_j, std::complex<double> *p, double *coul_fac)
{

    BaseThread *Th = BaseThread::getBaseThread(0);
    int tid = Th->get_thread_tid();
    if(tid < 0) tid = 0;
    if(tid == 0) tid = omp_get_thread_num();

    // HIP builds used to take the host branch below: each pair FFT went to the device and back twice,
    // with the kernel multiply on the host in between. Pw, GpuEleMul and gfac_dev all support HIP, so
    // HIP now keeps the transform on the device between the forward FFT, the multiply and the inverse.
#if CUDA_ENABLED || HIP_ENABLED
    if(ct.is_gamma)
    {
        double *pp = (double *)pwave->host_bufs[tid];
        PadR2C((double *)psi_i, (double *)psi_j, pp);
        pwave->FftForward(pp, p, true, false, true);
        GpuEleMul(gfac_dev_packed, (std::complex<double> *)pwave->dev_bufs[tid], pwave->global_basis_packed, pwave->streams[tid]);
        pwave->FftInverse(p, pp, false, true, true);
        UnpadR2C(pp, pp);
        for(size_t idx=0;idx < pwave->pbasis;idx++) p[idx] = std::complex<double>(pp[idx], 0.0);
    }
    else
    {
        exx_pair_density(psi_i, psi_j, p, pwave->pbasis);
        pwave->FftForward(p, p, true, false, true);
        GpuEleMul(gfac_dev, (std::complex<double> *)pwave->dev_bufs[tid], pwave->global_basis, pwave->streams[tid]);
        pwave->FftInverse(p, p, false, true, true);
    }
#else
    if(ct.is_gamma)
    {
        double *tbf = (double *)pwave->host_bufs[tid];
        for(size_t idx=0;idx < pwave->pbasis;idx++) tbf[idx] = std::real(psi_i[idx] * psi_j[idx]);
        pwave->FftForward(tbf, p);
        for(size_t idx=0;idx < pwave->global_basis_packed;idx++) p[idx] *= gfac_packed[idx];
        pwave->FftInverse(p, tbf);
        for(size_t idx=0;idx < pwave->global_basis;idx++) p[idx] = std::complex<double>(tbf[idx], 0.0);
    }
    else
    {
#if SYCL_ENABLED
        if(ct.noncoll_factor == 1 && sycl_fftpair(psi_i, psi_j, p, coul_fac, tid)) return;
#endif
        exx_pair_density(psi_i, psi_j, p, pwave->pbasis);
        pwave->FftForward(p, p);
        for(size_t ig=0;ig < pwave->pbasis;ig++) p[ig] *= coul_fac[ig];
        pwave->FftInverse(p, p);
    }
#endif

}

template <class T> void Exxbase<T>::fftpair_gamma(double *psi_i, double *psi_j, double *p, double *workbuf, double *coul_fac, double *vg)
{
    BaseThread *Th = BaseThread::getBaseThread(0);
    int tid = Th->get_thread_tid();
    if(tid < 0) tid = 0;
    if(tid == 0) tid = omp_get_thread_num();
#if CUDA_ENABLED || HIP_ENABLED
        double *pp = (double *)pwave->host_bufs[tid];
        PadR2C(psi_i, psi_j, pp);
        pwave->FftForward(pp, (std::complex<double> *)p, true, false, true);
        GpuEleMul(gfac_dev_packed, (std::complex<double> *)pwave->dev_bufs[tid], pwave->global_basis_packed, pwave->streams[tid]);
        pwave->FftInverse((std::complex<double> *)p, pp, false, true, true);
        UnpadR2C(pp, p);
#elif SYCL_ENABLED && RMG_SYCL_PW_FFT
        double *pp = (double *)pwave->host_bufs[tid];
        PadR2C(psi_i, psi_j, pp);
        pwave->FftForward(pp, (std::complex<double> *)p, true, false, true);
        // Packed R2C and D2Z doesn't work yet for SYCL
        GpuEleMul(gfac_dev, (std::complex<double> *)pwave->dev_bufs[tid], pwave->global_basis, pwave->queues[tid]);
        pwave->FftInverse((std::complex<double> *)p, pp, false, true, true);
        UnpadR2C(pp, p);
#else
        double *pp = (double *)pwave->host_bufs[tid];
        std::complex<double> *ppp = (std::complex<double> *)pp;
        PadR2C(psi_i, psi_j, pp);
        pwave->FftForward(pp, ppp);
        for(size_t idx=0;idx < pwave->global_basis_packed;idx++) ppp[idx] *= gfac_packed[idx];
        pwave->FftInverse(ppp, workbuf, false, true, true);
        for(size_t idx=0;idx < pwave->global_basis;idx++) p[idx] = workbuf[idx];
#endif

}
template <class T> void Exxbase<T>::fftpair_gamma(double *psi_i, double *psi_j, double *p, float *workbuf, double *coul_fac, double *vg)
{
    BaseThread *Th = BaseThread::getBaseThread(0);
    int tid = Th->get_thread_tid();
    if(tid < 0) tid = 0;
    if(tid == 0) tid = omp_get_thread_num();

#if CUDA_ENABLED || HIP_ENABLED
        float *pp = (float *)pwave->host_bufs[tid];
        PadR2C((double *)psi_i, (double *)psi_j, pp);
        pwave->FftForward(pp, (std::complex<float> *)workbuf, true, false, true);
        GpuEleMul(gfac_dev_packed, (std::complex<float> *)pwave->dev_bufs[tid], pwave->global_basis_packed, pwave->streams[tid]);
        pwave->FftInverse((std::complex<float> *)workbuf, pp, false, true, true);
        UnpadR2C(pp, workbuf);
#elif SYCL_ENABLED && RMG_SYCL_PW_FFT
        float *pp = (float *)pwave->host_bufs[tid];
        PadR2C((double *)psi_i, (double *)psi_j, pp);
        pwave->FftForward(pp, (std::complex<float> *)workbuf, true, false, true);
        // Packed R2C and D2Z doesn't work yet for SYCL
        GpuEleMul(gfac_dev, (std::complex<float> *)pwave->dev_bufs[tid], pwave->global_basis, pwave->queues[tid]);
        pwave->FftInverse((std::complex<float> *)workbuf, pp, false, true, true);
        UnpadR2C(pp, workbuf);
#else
        float *pp = (float *)pwave->host_bufs[tid];
        std::complex<float> *ppp = (std::complex<float> *)pp;
        PadR2C((double *)psi_i, (double *)psi_j, pp);
        pwave->FftForward(pp, ppp);
        for(size_t idx=0;idx < pwave->global_basis_packed;idx++) ppp[idx] *= gfac_packed[idx];
        pwave->FftInverse(ppp, workbuf, false, true, true);
#endif
}

template void Exxbase<double>::fftpair(double *psi_i, double *psi_j, std::complex<double> *p, 
        std::complex<float> *workbuf, double *coul_fac);
template void Exxbase<std::complex<double>>::fftpair(std::complex<double> *psi_i, 
        std::complex<double> *psi_j, std::complex<double> *p,
        std::complex<float> *workbuf, double *coul_fac);
template <class T> void Exxbase<T>::fftpair(T *psi_i, T *psi_j, std::complex<double> *p, 
        std::complex<float> *workbuf, double *coul_fac)
{
    BaseThread *Th = BaseThread::getBaseThread(0);
    int tid = Th->get_thread_tid();
    if(tid < 0) tid = 0;
    if(tid == 0) tid = omp_get_thread_num();


#if CUDA_ENABLED || HIP_ENABLED
    if(ct.is_gamma)
    {
        float *pp = (float *)pwave->host_bufs[tid];
        PadR2C((double *)psi_i, (double *)psi_j, pp);
        pwave->FftForward(pp, workbuf, true, false, true);
        GpuEleMul(gfac_dev_packed, (std::complex<float> *)pwave->dev_bufs[tid], pwave->global_basis_packed, pwave->streams[tid]);
        pwave->FftInverse(workbuf, pp, false, true, true);
        UnpadR2C(pp, pp);
        for(size_t idx=0;idx < pwave->pbasis;idx++) workbuf[idx] = (std::complex<float>)pp[idx];
    }
    else
    {
        exx_pair_density(psi_i, psi_j, workbuf, pwave->pbasis);
        pwave->FftForward(workbuf, workbuf, true, false, true);
        GpuEleMul(gfac_dev, (std::complex<float> *)pwave->dev_bufs[tid], pwave->pbasis, pwave->streams[tid]);
        pwave->FftInverse(workbuf, workbuf, false, true, true);
    }
#else
    if(ct.is_gamma)
    {
        float *tbf = (float *)pwave->host_bufs[tid];
        for(size_t idx=0;idx < pwave->pbasis;idx++) tbf[idx] = std::real(psi_i[idx] * psi_j[idx]);
        pwave->FftForward(tbf, workbuf );
        for(size_t idx=0;idx < pwave->global_basis_packed;idx++) workbuf[idx] *= gfac_packed[idx];
        pwave->FftInverse(workbuf, tbf);
        for(size_t idx=0;idx < pwave->pbasis;idx++) workbuf[idx] = (std::complex<float>)tbf[idx];
    }
    else
    {
#if SYCL_ENABLED
        if(ct.noncoll_factor == 1 && sycl_fftpair(psi_i, psi_j, workbuf, coul_fac, tid)) return;
#endif
        exx_pair_density(psi_i, psi_j, workbuf, pwave->pbasis);
        pwave->FftForward(workbuf, workbuf);
        for(size_t ig=0;ig < pwave->pbasis;ig++) workbuf[ig] *= coul_fac[ig];
        pwave->FftInverse(workbuf, workbuf);
    }
#endif
}

#if SYCL_ENABLED
// Pw's oneMKL path is compiled out (see RMG_SYCL_PW_FFT above), so SYCL builds did every exchange pair
// FFT with host FFTW while the GPUs idled. These routines do the k-point pair FFTs on the device with
// full-grid complex transforms (no packed R2C layout): same row-major layout and unnormalised scaling as
// the FFTW plans in Pw, and the same Coulomb kernel (gfac_dev, refreshed by setup_gfac for every k-q).
template void Exxbase<double>::setup_sycl_fft(void);
template void Exxbase<std::complex<double>>::setup_sycl_fft(void);
template <class T> void Exxbase<T>::setup_sycl_fft(void)
{
    if(ct.is_gamma) return;
    if(std::getenv("RMG_EXX_HOST_FFT"))
    {
        rmg::printlog("Exchange pair FFTs stay on the host (RMG_EXX_HOST_FFT is set).\n");
        return;
    }
    int nthreads = std::max(ct.OMP_THREADS_PER_NODE, ct.MG_THREADS_PER_NODE);
    nthreads = std::max(nthreads, omp_get_max_threads());
    std::vector<std::int64_t> dims {(std::int64_t)pwave->global_dimx, (std::int64_t)pwave->global_dimy,
                                    (std::int64_t)pwave->global_dimz};
    try
    {
        for(int i = 0;i < nthreads;i++)
        {
            exx_q.emplace_back(ct.sycl_Q.get_context(), ct.sycl_Q.get_device(), sycl::property::queue::in_order());
            exx_plan_f.push_back(new oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::SINGLE,
                                                                  oneapi::mkl::dft::domain::COMPLEX>(dims));
            exx_plan_f.back()->commit(exx_q.back());
            exx_plan_d.push_back(new oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::DOUBLE,
                                                                  oneapi::mkl::dft::domain::COMPLEX>(dims));
            exx_plan_d.back()->commit(exx_q.back());
            exx_dbuf.push_back(sycl::malloc_device<std::complex<double>>(pwave->pbasis, exx_q.back()));
            if(!exx_dbuf.back()) throw std::runtime_error("sycl::malloc_device failed");
        }
        rmg::printlog("Exchange pair FFTs on the GPU (oneMKL DFT, %d queues, grid %d x %d x %d).\n",
                      nthreads, pwave->global_dimx, pwave->global_dimy, pwave->global_dimz);
    }
    catch(std::exception const &e)
    {
        rmg::printlog("Exchange pair FFTs stay on the host: device FFT setup failed (%s).\n", e.what());
        free_sycl_fft();
    }
}

template void Exxbase<double>::free_sycl_fft(void);
template void Exxbase<std::complex<double>>::free_sycl_fft(void);
template <class T> void Exxbase<T>::free_sycl_fft(void)
{
    if(!exx_q.empty())
    {
        exx_q[0].wait();
        if(exx_dpsi) sycl::free(exx_dpsi, exx_q[0]);
        if(exx_dpi) sycl::free(exx_dpi, exx_q[0]);
        if(exx_dv) sycl::free(exx_dv, exx_q[0]);
    }
    exx_dpsi = exx_dpi = exx_dv = nullptr;
    exx_dpsi_cap = 0;
    for(size_t i = 0;i < exx_q.size();i++)
    {
        exx_q[i].wait();
        if(i < exx_dbuf.size() && exx_dbuf[i]) sycl::free(exx_dbuf[i], exx_q[i]);
    }
    for(auto p : exx_plan_f) delete p;
    for(auto p : exx_plan_d) delete p;
    exx_dbuf.clear();
    exx_plan_f.clear();
    exx_plan_d.clear();
    exx_q.clear();
}

// Single precision: the pair product is formed on the host (as in the CUDA path), transformed on the
// device, multiplied by the Coulomb kernel there and transformed back. Returns false, so the caller uses
// the host path, when the device FFTs are not set up or the kernel is not gfac (only gfac is on the device).
template bool Exxbase<double>::sycl_fftpair(double *psi_i, double *psi_j, std::complex<float> *workbuf,
                                            double *coul_fac, int tid);
template bool Exxbase<std::complex<double>>::sycl_fftpair(std::complex<double> *psi_i, std::complex<double> *psi_j,
                                                          std::complex<float> *workbuf, double *coul_fac, int tid);
template <class T> bool Exxbase<T>::sycl_fftpair(T *psi_i, T *psi_j, std::complex<float> *workbuf, double *coul_fac, int tid)
{
    if(exx_q.empty() || coul_fac != gfac || tid < 0 || tid >= (int)exx_q.size()) return false;
    size_t n = pwave->pbasis;
    for(size_t idx=0;idx < n;idx++) workbuf[idx] = std::complex<float>(psi_i[idx] * std::conj(psi_j[idx]));
    sycl::queue &q = exx_q[tid];
    std::complex<float> *d = (std::complex<float> *)exx_dbuf[tid];
    double *g = gfac_dev;
    try
    {
        sycl::event e1 = q.memcpy(d, workbuf, n*sizeof(std::complex<float>));
        sycl::event e2 = oneapi::mkl::dft::compute_forward(*exx_plan_f[tid], d, {e1});
        sycl::event e3 = q.submit([&](sycl::handler &h) {
            h.depends_on(e2);
            h.parallel_for(sycl::range<1>(n), [=](sycl::id<1> i) { d[i] = ((float)g[i]) * d[i]; });
        });
        sycl::event e4 = oneapi::mkl::dft::compute_backward(*exx_plan_f[tid], d, {e3});
        q.memcpy(workbuf, d, n*sizeof(std::complex<float>), e4).wait_and_throw();
    }
    catch(std::exception const &e)
    {
        rmg::error((std::string("Exchange pair FFT on the GPU failed: ") + e.what() + "\n").c_str());
    }
    return true;
}

// Double precision (use_float_fft false), same steps.
template bool Exxbase<double>::sycl_fftpair(double *psi_i, double *psi_j, std::complex<double> *p,
                                            double *coul_fac, int tid);
template bool Exxbase<std::complex<double>>::sycl_fftpair(std::complex<double> *psi_i, std::complex<double> *psi_j,
                                                          std::complex<double> *p, double *coul_fac, int tid);
template <class T> bool Exxbase<T>::sycl_fftpair(T *psi_i, T *psi_j, std::complex<double> *p, double *coul_fac, int tid)
{
    if(exx_q.empty() || coul_fac != gfac || tid < 0 || tid >= (int)exx_q.size()) return false;
    size_t n = pwave->pbasis;
    for(size_t idx=0;idx < n;idx++) p[idx] = psi_i[idx] * std::conj(psi_j[idx]);
    sycl::queue &q = exx_q[tid];
    std::complex<double> *d = exx_dbuf[tid];
    double *g = gfac_dev;
    try
    {
        sycl::event e1 = q.memcpy(d, p, n*sizeof(std::complex<double>));
        sycl::event e2 = oneapi::mkl::dft::compute_forward(*exx_plan_d[tid], d, {e1});
        sycl::event e3 = q.submit([&](sycl::handler &h) {
            h.depends_on(e2);
            h.parallel_for(sycl::range<1>(n), [=](sycl::id<1> i) { d[i] = g[i] * d[i]; });
        });
        sycl::event e4 = oneapi::mkl::dft::compute_backward(*exx_plan_d[tid], d, {e3});
        q.memcpy(p, d, n*sizeof(std::complex<double>), e4).wait_and_throw();
    }
    catch(std::exception const &e)
    {
        rmg::error((std::string("Exchange pair FFT on the GPU failed: ") + e.what() + "\n").c_str());
    }
    return true;
}

// Upload the states j of psi_q that this rank handles for the current q (myj) to exx_dpsi, contiguous in
// myj order. Returns false, and the caller uses the host path, if the device FFTs are not set up, the
// kernel is not gfac or the device buffers cannot be allocated.
template bool Exxbase<double>::sycl_vexx_upload(std::complex<double> *psi_q, std::vector<int> &myj);
template bool Exxbase<std::complex<double>>::sycl_vexx_upload(std::complex<double> *psi_q, std::vector<int> &myj);
template <class T> bool Exxbase<T>::sycl_vexx_upload(std::complex<double> *psi_q, std::vector<int> &myj)
{
    if(exx_q.empty()) return false;
    size_t n = pwave->pbasis;
    sycl::queue &q = exx_q[0];
    try
    {
        if(!exx_dpi) exx_dpi = sycl::malloc_device<std::complex<double>>(n, q);
        if(!exx_dv) exx_dv = sycl::malloc_device<std::complex<double>>(n, q);
        if(myj.size() > exx_dpsi_cap)
        {
            if(exx_dpsi) sycl::free(exx_dpsi, q);
            exx_dpsi_cap = 0;
            exx_dpsi = sycl::malloc_device<std::complex<double>>(n * myj.size(), q);
            if(exx_dpsi) exx_dpsi_cap = myj.size();
        }
        if(!exx_dpi || !exx_dv || (myj.size() && !exx_dpsi))
        {
            rmg::printlog("Exchange rows stay on the host: device buffers for %zu states could not be allocated.\n", myj.size());
            return false;
        }
        for(size_t t = 0;t < myj.size();t++)
            q.memcpy(exx_dpsi + t*n, psi_q + (size_t)myj[t]*n, n*sizeof(std::complex<double>));
        q.wait_and_throw();
    }
    catch(std::exception const &e)
    {
        rmg::error((std::string("Exchange state upload to the GPU failed: ") + e.what() + "\n").c_str());
    }
    return true;
}

// vrow = sum_t cj[t] * psi_j * IFFT(gfac * FFT(psi_i * conj(psi_j))), j = myj[t], the same sum as the
// host loop in Vexx (unnormalised transforms, single precision transforms when use_float_fft). The
// pending MPI_Ireduce_scatter of the previous row is progressed while the device works.
template bool Exxbase<double>::sycl_vexx_row(std::complex<double> *psi_i, std::vector<int> &myj, std::vector<double> &cj,
                                             bool use_float_fft, std::complex<double> *vrow, MPI_Request *req);
template bool Exxbase<std::complex<double>>::sycl_vexx_row(std::complex<double> *psi_i, std::vector<int> &myj, std::vector<double> &cj,
                                                           bool use_float_fft, std::complex<double> *vrow, MPI_Request *req);
template <class T> bool Exxbase<T>::sycl_vexx_row(std::complex<double> *psi_i, std::vector<int> &myj, std::vector<double> &cj,
                                                  bool use_float_fft, std::complex<double> *vrow, MPI_Request *req)
{
    size_t n = pwave->pbasis;
    sycl::queue &q = exx_q[0];
    double *pi = (double *)exx_dpi;
    double *v = (double *)exx_dv;
    double *g = gfac_dev;
    try
    {
        sycl::event ev = q.memcpy(exx_dpi, psi_i, n*sizeof(std::complex<double>));
        ev = q.memset(exx_dv, 0, n*sizeof(std::complex<double>));
        for(size_t t = 0;t < myj.size();t++)
        {
            double *pj = (double *)(exx_dpsi + t*n);
            double c = cj[t];
            if(use_float_fft)
            {
                float *d = (float *)exx_dbuf[0];
                q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> id) {
                    size_t i = id[0];
                    double a = pi[2*i], b = pi[2*i+1], x = pj[2*i], y = pj[2*i+1];
                    d[2*i] = (float)(a*x + b*y);
                    d[2*i+1] = (float)(b*x - a*y);
                });
                oneapi::mkl::dft::compute_forward(*exx_plan_f[0], (std::complex<float> *)d);
                q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> id) {
                    size_t i = id[0];
                    float f = (float)g[i];
                    d[2*i] *= f;
                    d[2*i+1] *= f;
                });
                oneapi::mkl::dft::compute_backward(*exx_plan_f[0], (std::complex<float> *)d);
                ev = q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> id) {
                    size_t i = id[0];
                    double xr = (double)d[2*i], xi = (double)d[2*i+1], yr = pj[2*i], yi = pj[2*i+1];
                    v[2*i] += c * (xr*yr - xi*yi);
                    v[2*i+1] += c * (xr*yi + xi*yr);
                });
            }
            else
            {
                double *d = (double *)exx_dbuf[0];
                q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> id) {
                    size_t i = id[0];
                    double a = pi[2*i], b = pi[2*i+1], x = pj[2*i], y = pj[2*i+1];
                    d[2*i] = a*x + b*y;
                    d[2*i+1] = b*x - a*y;
                });
                oneapi::mkl::dft::compute_forward(*exx_plan_d[0], (std::complex<double> *)d);
                q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> id) {
                    size_t i = id[0];
                    d[2*i] *= g[i];
                    d[2*i+1] *= g[i];
                });
                oneapi::mkl::dft::compute_backward(*exx_plan_d[0], (std::complex<double> *)d);
                ev = q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> id) {
                    size_t i = id[0];
                    double xr = d[2*i], xi = d[2*i+1], yr = pj[2*i], yi = pj[2*i+1];
                    v[2*i] += c * (xr*yr - xi*yi);
                    v[2*i+1] += c * (xr*yi + xi*yr);
                });
            }
        }
        ev = q.memcpy(vrow, exx_dv, n*sizeof(std::complex<double>));
        int flag = 0;
        MPI_Status mrstatus;
        while(ev.get_info<sycl::info::event::command_execution_status>() != sycl::info::event_command_status::complete)
            MPI_Test(req, &flag, &mrstatus);
        q.wait_and_throw();
    }
    catch(std::exception const &e)
    {
        rmg::error((std::string("Exchange row on the GPU failed: ") + e.what() + "\n").c_str());
    }
    return true;
}
#endif




// This implements different ways of handling the divergence at G=0
template void Exxbase<double>::setup_gfac(double *kq);
template void Exxbase<std::complex<double>>::setup_gfac(double *kq);
template <class T> void Exxbase<T>::setup_gfac(double *kq)
{
    std::fill(gfac, gfac+pwave->pbasis, 0.0);
    std::fill(gfac_packed, gfac_packed+pwave->global_basis_packed, 0.0);


    double eps = 1.0e-5;
    // for HSE
    if(std::abs(erfc_scrlen) > eps) scr_type = ERFC_SCREENING;
    // for Gaupbe
    if(std::abs(gau_scrlen) > eps)
    {
        scr_type = GAU_SCREENING;
        ct.gamma_extrapolation = false;
    }

    double a0 = 1.0;
    if(scr_type == GAU_SCREENING)
    {
        if (gau_scrlen < eps) gau_scrlen = 0.15;
        a0 = pow(PI / gau_scrlen, 1.5);
    }

    for(size_t ig=0;ig < pwave->pbasis;ig++)
    {
        double qq, v0, v1, v2;
        v0 = kq[0] + pwave->g[ig].a[0] * tpiba; 
        v1 = kq[1] + pwave->g[ig].a[1] * tpiba; 
        v2 = kq[2] + pwave->g[ig].a[2] * tpiba; 
        qq = v0* v0 + v1 * v1 + v2 * v2;

        //  if(!pwave->gmask[ig]) continue;
        double fac = 1.0;
        if (ct.gamma_extrapolation)
        {
            bool on_double_grid = true;
            double qa0 = (v0 * Rmg_L.a0[0] + v1 * Rmg_L.a0[1] +v2 * Rmg_L.a0[2])/twoPI;
            double qa1 = (v0 * Rmg_L.a1[0] + v1 * Rmg_L.a1[1] +v2 * Rmg_L.a1[2])/twoPI;
            double qa2 = (v0 * Rmg_L.a2[0] + v1 * Rmg_L.a2[1] +v2 * Rmg_L.a2[2])/twoPI;
            qa0 = qa0/2.0 * ct.qpoint_mesh[0];
            qa1 = qa1/2.0 * ct.qpoint_mesh[1];
            qa2 = qa2/2.0 * ct.qpoint_mesh[2];
            if( std::abs(qa0 - std::round(qa0)) > eps )
                on_double_grid = false;
            if( std::abs(qa1 - std::round(qa1)) > eps )
                on_double_grid = false;
            if( std::abs(qa2 - std::round(qa2)) > eps )
                on_double_grid = false;

            fac = 8.0/7.0;
            if(on_double_grid) fac = 0.0;
        }
        if(scr_type == GAU_SCREENING)
        {
            gfac[ig] = a0 * exp(-qq / 4.0 / gau_scrlen);
        }
        else if (qq < eps)
        {
            gfac[ig] = -exxdiv;
            // Without gamma extrapolation the q->0 limit of the screened (or Yukawa) kernel is
            // finite and is added back, as in QE g2_convolution.
            if(!ct.gamma_extrapolation)
            {
                if(scr_type == ERFC_SCREENING)
                    gfac[ig] += PI / (erfc_scrlen*erfc_scrlen);
                else if(std::abs(yukawa) > eps)
                    gfac[ig] += fourPI / yukawa;
            }
        }
        else if(scr_type == ERFC_SCREENING)
        {

            gfac[ig] = fourPI * (1.0 - exp(-qq / 4.0 / (erfc_scrlen*erfc_scrlen))) /qq * fac;
        }
        else
        {
            gfac[ig] = fourPI/(qq + yukawa) * fac; 
        }

    }

    int xstride = pwave->global_dimy*pwave->global_dimz;
    int ystride = pwave->global_dimz;
    int ig=0;
    for(int ix=0;ix < pwave->global_dimx;ix++)
      for(int iy=0;iy < pwave->global_dimy;iy++)
        for(int iz=0;iz < pwave->global_dimz/2+1;iz++)
        {
            gfac_packed[ig++] = gfac[ix*xstride + iy*ystride + iz];
        }


#if CUDA_ENABLED || HIP_ENABLED || SYCL_ENABLED
    gpuMemcpy(gfac_dev, gfac, pwave->pbasis*sizeof(double),  gpuMemcpyHostToDevice);
    gpuMemcpy(gfac_dev_packed, gfac_packed, pwave->global_basis_packed*sizeof(double), gpuMemcpyHostToDevice);
    if(!gfac_async_rows) rmg::sync_device();
#endif
}

// Updates one row of the gamma point exchange potential: the change of every occupied row
// (r < nocc) enters the RMS sum, then the new row is mixed into vexx (or copied in on the first
// exchange step and when no mixing is requested). Every row, the last one included, is treated
// the same way.
// Mixing factor of the outer EXX loop for this Vexx call (see exx_vexx_mixing).
static double exx_mixing_factor(void)
{
    if(ct.exx_vexx_mixing_used > 0.0) return ct.exx_vexx_mixing_used;
    return (ct.exx_vexx_mixing > 0.0) ? ct.exx_vexx_mixing : 1.0;
}

static void exx_update_row(double *vrow, const double *nrow, int pbasis, int r, int nocc, double &rms)
{
    if(r < nocc)
    {
        double t1 = 0.0;
        for(int idx=0;idx < pbasis;idx++) t1 += (nrow[idx] - vrow[idx])*(nrow[idx] - vrow[idx]);
        rms += t1;
    }
    double cm = exx_mixing_factor();
    // cm < 1 damps the outer loop, cm > 1 extrapolates (over-relaxes) it.
    if(ct.exx_steps > 0 && cm != 1.0)
    {
        for(int idx=0;idx < pbasis;idx++) vrow[idx] = cm*nrow[idx] + (1.0 - cm)*vrow[idx];
    }
    else
    {
        std::memcpy(vrow, nrow, pbasis * sizeof(double));
    }
}

// Number of whole orbitals moved per MPI_Alltoallv in StatesToFull/FullToStates. Keeps the
// counts on the whole-orbital side below INT_MAX and the temporary buffer near 2 GB.
static int transpose_substep(size_t ngrid, size_t elsize)
{
    size_t by_int = (size_t)INT_MAX / ngrid;
    size_t by_mem = ((size_t)2 << 30) / (ngrid * elsize);
    return (int)std::max<size_t>(1, std::min(by_int, by_mem));
}

template void Exxbase<double>::StatesToFull(double *, const std::vector<int> &, const std::vector<int> &, double *,
        const std::function<void(double *, int, int)> &);
template void Exxbase<std::complex<double>>::StatesToFull(std::complex<double> *, const std::vector<int> &,
        const std::vector<int> &, std::complex<double> *, const std::function<void(std::complex<double> *, int, int)> &);
template <class T> void Exxbase<T>::StatesToFull(T *local, const std::vector<int> &start, const std::vector<int> &count, T *full,
        const std::function<void(T *, int, int)> &sink)
{
    MPI_Datatype wtype = (typeid(T) == typeid(std::complex<double>)) ? MPI_DOUBLE_COMPLEX : MPI_DOUBLE;
    int npes = G.get_NPES();
    int me = G.get_rank();
    size_t gdimy = (size_t)G.get_NY_GRID(1);
    size_t gdimz = (size_t)G.get_NZ_GRID(1);
    size_t ngrid = (size_t)G.get_NX_GRID(1) * gdimy * gdimz;

    // Sending side counts in local orbital pieces (pbasis values), so displacements are state
    // numbers. Receiving side counts in values, bounded by the sub step size.
    MPI_Datatype piece;
    MPI_Type_contiguous(pbasis, wtype, &piece);
    MPI_Type_commit(&piece);

    int sub = transpose_substep(ngrid, sizeof(T));
    int maxc = *std::max_element(count.begin(), count.end());
    std::vector<int> scnt(npes), sdsp(npes), rcnt(npes), rdsp(npes);
    std::vector<T> rbuf;

    for(int u0 = 0;u0 < maxc;u0 += sub)
    {
        size_t nmine = (size_t)std::max(0, std::min(sub, count[me] - u0));
        for(int q = 0;q < npes;q++)
        {
            scnt[q] = std::max(0, std::min(sub, count[q] - u0));
            sdsp[q] = start[q] + u0;
            rcnt[q] = (int)(nmine * (size_t)recvcounts[q]);
            rdsp[q] = (int)(nmine * recvoffsets[q]);
        }
        rbuf.resize(nmine * ngrid);
        MPI_Alltoallv(local, scnt.data(), sdsp.data(), piece, rbuf.data(), rcnt.data(), rdsp.data(), wtype, G.comm);
        if(sink)
        {
            sink(rbuf.data(), (int)nmine, u0);
            continue;
        }

        // rbuf holds, for each source rank, its subdomain of every state in this sub step.
        T *out = full + (size_t)u0 * ngrid;
#pragma omp parallel for collapse(2)
        for(int q = 0;q < npes;q++)
        {
            for(int k = 0;k < (int)nmine;k++)
            {
                size_t dx = (size_t)dimsx[q], dy = (size_t)dimsy[q], dz = (size_t)dimsz[q];
                size_t xo = (size_t)xoffsets[q], yo = (size_t)yoffsets[q], zo = (size_t)zoffsets[q];
                const T *src = &rbuf[nmine * recvoffsets[q] + (size_t)k * (size_t)recvcounts[q]];
                T *dst = &out[(size_t)k * ngrid];
                for(size_t ix = 0;ix < dx;ix++)
                    for(size_t iy = 0;iy < dy;iy++)
                        for(size_t iz = 0;iz < dz;iz++)
                            dst[(ix + xo) * gdimy * gdimz + (iy + yo) * gdimz + iz + zo] = src[ix * dy * dz + iy * dz + iz];
            }
        }
    }
    MPI_Type_free(&piece);
}

template void Exxbase<double>::FullToStates(double *, const std::vector<int> &, const std::vector<int> &, double *,
        const std::function<void(double *, int, int)> &);
template void Exxbase<std::complex<double>>::FullToStates(std::complex<double> *, const std::vector<int> &,
        const std::vector<int> &, std::complex<double> *, const std::function<void(std::complex<double> *, int, int)> &);
template <class T> void Exxbase<T>::FullToStates(T *full, const std::vector<int> &start, const std::vector<int> &count, T *local,
        const std::function<void(T *, int, int)> &source)
{
    MPI_Datatype wtype = (typeid(T) == typeid(std::complex<double>)) ? MPI_DOUBLE_COMPLEX : MPI_DOUBLE;
    int npes = G.get_NPES();
    int me = G.get_rank();
    size_t gdimy = (size_t)G.get_NY_GRID(1);
    size_t gdimz = (size_t)G.get_NZ_GRID(1);
    size_t ngrid = (size_t)G.get_NX_GRID(1) * gdimy * gdimz;

    MPI_Datatype piece;
    MPI_Type_contiguous(pbasis, wtype, &piece);
    MPI_Type_commit(&piece);

    int sub = transpose_substep(ngrid, sizeof(T));
    int maxc = *std::max_element(count.begin(), count.end());
    std::vector<int> scnt(npes), sdsp(npes), rcnt(npes), rdsp(npes);
    std::vector<T> sbuf;

    for(int u0 = 0;u0 < maxc;u0 += sub)
    {
        size_t nmine = (size_t)std::max(0, std::min(sub, count[me] - u0));
        sbuf.resize(nmine * ngrid);
        if(source)
        {
            source(sbuf.data(), (int)nmine, u0);
        }
        else
        {
        const T *in = full + (size_t)u0 * ngrid;
#pragma omp parallel for collapse(2)
        for(int q = 0;q < npes;q++)
        {
            for(int k = 0;k < (int)nmine;k++)
            {
                size_t dx = (size_t)dimsx[q], dy = (size_t)dimsy[q], dz = (size_t)dimsz[q];
                size_t xo = (size_t)xoffsets[q], yo = (size_t)yoffsets[q], zo = (size_t)zoffsets[q];
                T *dst = &sbuf[nmine * recvoffsets[q] + (size_t)k * (size_t)recvcounts[q]];
                const T *src = &in[(size_t)k * ngrid];
                for(size_t ix = 0;ix < dx;ix++)
                    for(size_t iy = 0;iy < dy;iy++)
                        for(size_t iz = 0;iz < dz;iz++)
                            dst[ix * dy * dz + iy * dz + iz] = src[(ix + xo) * gdimy * gdimz + (iy + yo) * gdimz + iz + zo];
            }
        }
        }

        for(int q = 0;q < npes;q++)
        {
            scnt[q] = (int)(nmine * (size_t)recvcounts[q]);
            sdsp[q] = (int)(nmine * recvoffsets[q]);
            rcnt[q] = std::max(0, std::min(sub, count[q] - u0));
            rdsp[q] = start[q] + u0;
        }
        MPI_Alltoallv(sbuf.data(), scnt.data(), sdsp.data(), wtype, local, rcnt.data(), rdsp.data(), piece, G.comm);
    }
    MPI_Type_free(&piece);
}

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
// Gamma point exchange potential without the wavefunction file.
//
// Each rank owns a block of outer states (rows). Rows are processed in tiles of T; for each tile
// the occupied orbitals make one trip around a ring of all ranks in chunks of C (ExxGpuRing), and
// every rank adds the contribution of every pair to its own rows on the GPU, so rows need no
// reduction. Tiles and chunks are cut out of the domain decomposed (filtered) psi with in memory
// transposes when they are needed, so neither device nor host memory grows with the number of
// states. The finished rows are transposed back and the RMS change and mixing are applied exactly
// as in the file based loop below.
template <> bool Exxbase<double>::VexxGammaRing(double *vexx, bool use_float_fft)
{
    if(!ExxGpuRing::Enabled()) return false;
    if(pwave->pbasis != (size_t)pwave->global_dimx * (size_t)pwave->global_dimy * (size_t)pwave->global_dimz) return false;
    if(pwave->pbasis > (size_t)INT_MAX) return false;
    if(ct.noncoll) return false;

    double scale = - 1.0 / (double)pwave->global_basis;
    double occ_norm = (ct.nspin == 1) ? 0.5 : 1.0;
    int npes = G.get_NPES();
    int me = G.get_rank();
    size_t ngrid = pwave->pbasis;
    int nx = pwave->global_dimx, ny = pwave->global_dimy, nz = pwave->global_dimz;

    // Same definition as in the file based loop: one past the highest occupied state on any rank.
    int nocc = 0;
    for(int st=0;st < nstates;st++) if(occ[st] > 1.0e-6) nocc = st+1;
    MPI_Allreduce(MPI_IN_PLACE, &nocc, 1, MPI_INT, MPI_MAX, G.comm);
    if(nocc == 0) return false;

    auto split = [npes](int n, std::vector<int> &start, std::vector<int> &count) {
        start.assign(npes, 0);
        count.assign(npes, 0);
        int block = n / npes, rem = n % npes, s = 0;
        for(int r = 0;r < npes;r++)
        {
            count[r] = block + ((r < rem) ? 1 : 0);
            start[r] = s;
            s += count[r];
        }
    };
    // Piece [t*step, t*step+step) of every rank's block.
    auto piece = [npes](const std::vector<int> &bstart, const std::vector<int> &bcount, int t, int step,
                        std::vector<int> &start, std::vector<int> &count) {
        start.resize(npes);
        count.resize(npes);
        for(int r = 0;r < npes;r++)
        {
            count[r] = std::max(0, std::min(step, bcount[r] - t * step));
            start[r] = bstart[r] + t * step;
        }
    };

    std::vector<int> rstart, rcount, ostart, ocount, ustart, ucount;
    split(nstates, rstart, rcount);
    split(nocc, ostart, ocount);
    // For the symmetric ring every rank holds a balanced share of the occupied states followed by
    // a balanced share of the unoccupied ones, so all ranks have the same mix of rows.
    split(nstates - nocc, ustart, ucount);
    for(int r = 0;r < npes;r++) ustart[r] += nocc;
    int maxsym = 0;
    for(int r = 0;r < npes;r++) maxsym = std::max(maxsym, ocount[r] + ucount[r]);
    int maxrows = *std::max_element(rcount.begin(), rcount.end());
    int maxj = *std::max_element(ocount.begin(), ocount.end());

    // Tile and chunk sizes from free device memory, the same on every rank.
#if HIP_ENABLED
    gpuSetDevice(ct.hip_dev);
#elif CUDA_ENABLED
    gpuSetDevice(ct.cu_dev);
#endif
    if(ct.verbose)
    {
        // Free device memory at entry, min and max over ranks. A steady decrease from call to call
        // means device memory is not being returned between calls.
        size_t fb = 0, tb = 0;
        ExxGpuRing::DeviceMemory(fb, tb);
        double fmin = (double)fb / 1.0e9, fmax = fmin;
        MPI_Allreduce(MPI_IN_PLACE, &fmin, 1, MPI_DOUBLE, MPI_MIN, G.comm);
        MPI_Allreduce(MPI_IN_PLACE, &fmax, 1, MPI_DOUBLE, MPI_MAX, G.comm);
        if(pct.gridpe == 0)
            printf("Exx: free device memory at entry %.2f .. %.2f GB of %.2f GB (exx step %d)\n",
                   fmin, fmax, (double)tb / 1.0e9, ct.exx_steps);
        fflush(stdout);
    }
    int T = 0, C = 0;
    int sizes[2] = {INT_MAX, INT_MAX};
    if(ExxGpuRing::ChooseSizes(nx, ny, nz, use_float_fft, ExxGpuRing::DefaultMaxBatch(), std::max(maxrows, maxsym), maxj, T, C))
    {
        sizes[0] = T;
        sizes[1] = C;
    }
    else
    {
        sizes[0] = sizes[1] = 0;
    }
    MPI_Allreduce(MPI_IN_PLACE, sizes, 2, MPI_INT, MPI_MIN, G.comm);
    T = sizes[0];
    C = sizes[1];
    if(T < 1 || C < 1)
    {
        if(pct.gridpe == 0) printf("Exx: not enough device memory for the GPU ring. Using the file based path.\n");
        return false;
    }

    std::vector<double> w(nocc);
    for(int j = 0;j < nocc;j++) w[j] = scale * occ_norm * occ[j];

    ExxGpuRing *ring = nullptr;
    int ok = 1;
    try
    {
        ring = new ExxGpuRing(nx, ny, nz, w.data(), nocc, gfac_dev_packed, use_float_fft,
                              ExxGpuRing::DefaultMaxBatch(), T, C);
    }
    catch(const std::exception &e)
    {
        printf("Exx rank %d: %s\n", me, e.what());
        ok = 0;
    }
    MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, G.comm);
    if(!ok)
    {
        delete ring;
        if(pct.gridpe == 0) printf("Exx: GPU ring setup failed. Using the file based path.\n");
        return false;
    }

    // Symmetric ring when all of a rank's rows fit in one tile (T is the same on every rank), unless
    // switched off with RMG_EXX_SYM=0. Otherwise the rows are processed in tiles without symmetry.
    const char *symenv = std::getenv("RMG_EXX_SYM");
    bool sym = (T >= maxsym) && !(symenv && std::strcmp(symenv, "0") == 0);
    int ntiles = sym ? 1 : (maxrows + T - 1) / T;
    int nchunks = (maxj + C - 1) / C;
    if(ct.verbose && pct.gridpe == 0)
        printf("Exx: GPU ring over %d ranks%s: up to %d rows in %d tile(s) of %d, up to %d occupied orbitals "
               "in %d chunk(s) of %d, batch %d\n", npes, sym ? " (symmetric)" : "", sym ? maxsym : maxrows,
               ntiles, T, maxj, nchunks, C, ring->BatchSize());

    // Reorder the transposed pieces on the GPU when the decomposition is a regular slab grid
    // (it always is in RMG); otherwise reorder on the host. Every rank must take the same path.
    int gpu_xfer = 0;
    try
    {
        gpu_xfer = ring->SetLayout(dimsx, dimsy, dimsz, xoffsets, yoffsets, zoffsets, recvcounts, recvoffsets) ? 1 : 0;
    }
    catch(const std::exception &e)
    {
        gpu_xfer = 0;
    }
    MPI_Allreduce(MPI_IN_PLACE, &gpu_xfer, 1, MPI_INT, MPI_MIN, G.comm);
    if(ct.verbose && pct.gridpe == 0 && !gpu_xfer)
        printf("Exx: transposes reordered on the host\n");

    std::vector<double> rows, chunk;
    if(!gpu_xfer)
    {
        rows.resize((size_t)T * ngrid);
        chunk.resize((size_t)C * ngrid);
    }
    std::vector<double> vnew((size_t)nstates * (size_t)pbasis);
    std::vector<int> tstart, tcount, cstart, ccount;
    auto load_rows = [ring](double *p, int n, int u0) { ring->LoadRowsSub(p, n, u0); };
    auto load_chunk = [ring](double *p, int n, int u0) { ring->LoadChunkSub(p, n, u0); };
    auto pack_rows = [ring](double *p, int n, int u0) { ring->PackRowsSub(p, n, u0); };

    // Filter and orthogonalise as WriteWfsToSingleFile does. psi is restored at the end.
    {
        RmgTimer RT1("5-Functional: Exx filter");
        filter_wfgrid(psi, ct.exx_filter_fraction);
    }

    // A failure inside the ring cannot be recovered collectively (other ranks may be waiting on
    // this one), so report it with the rank and abort the job cleanly instead of dumping core.
    try
    {
        if(sym)
        {
            // Rows: occupied share first, then the unoccupied share. Chunks come from the resident
            // occupied rows, so no transposes are needed for them.
            int no = ocount[me], nu = ucount[me];
            auto load_occ = [ring](double *p, int n, int u0) { ring->LoadRowsSub(p, n, u0); };
            auto load_unocc = [ring, no](double *p, int n, int u0) { ring->LoadRowsSub(p, n, no + u0); };
            auto pack_occ = [ring](double *p, int n, int u0) { ring->PackRowsSub(p, n, u0); };
            auto pack_unocc = [ring, no](double *p, int n, int u0) { ring->PackRowsSub(p, n, no + u0); };
            {
                RmgTimer RT1("5-Functional: Exx transpose");
                if(gpu_xfer)
                {
                    StatesToFull(psi, ostart, ocount, nullptr, load_occ);
                    StatesToFull(psi, ustart, ucount, nullptr, load_unocc);
                }
                else
                {
                    StatesToFull(psi, ostart, ocount, rows.data());
                    ring->LoadRowsFull(rows.data(), no, 0);
                    StatesToFull(psi, ustart, ucount, rows.data());
                    ring->LoadRowsFull(rows.data(), nu, no);
                }
            }
            ring->ResetRows(no + nu);

            for(int c = 0;c < nchunks;c++)
            {
                piece(ostart, ocount, c, C, cstart, ccount);
                ring->LoadChunkFromRows(c * C, ccount[me]);
                RmgTimer RT1("5-Functional: Exx potential fft");
                ring->RunSym(G.comm, cstart, ccount, no, ostart[me], c * C);
            }

            RmgTimer RT1("5-Functional: Exx transpose");
            if(gpu_xfer)
            {
                FullToStates(nullptr, ostart, ocount, vnew.data(), pack_occ);
                FullToStates(nullptr, ustart, ucount, vnew.data(), pack_unocc);
            }
            else
            {
                ring->GetRows(rows.data());
                FullToStates(rows.data(), ostart, ocount, vnew.data());
                FullToStates(rows.data() + (size_t)no * ngrid, ustart, ucount, vnew.data());
            }
        }
        else
        for(int t = 0;t < ntiles;t++)
        {
            piece(rstart, rcount, t, T, tstart, tcount);
            {
                RmgTimer RT1("5-Functional: Exx transpose");
                if(gpu_xfer)
                {
                    StatesToFull(psi, tstart, tcount, nullptr, load_rows);
                }
                else
                {
                    StatesToFull(psi, tstart, tcount, rows.data());
                    ring->LoadRowsFull(rows.data(), tcount[me]);
                }
            }
            ring->ResetRows(tcount[me]);

            for(int c = 0;c < nchunks;c++)
            {
                piece(ostart, ocount, c, C, cstart, ccount);
                {
                    RmgTimer RT1("5-Functional: Exx transpose");
                    if(gpu_xfer)
                    {
                        StatesToFull(psi, cstart, ccount, nullptr, load_chunk);
                    }
                    else
                    {
                        StatesToFull(psi, cstart, ccount, chunk.data());
                        ring->LoadChunkFull(chunk.data(), ccount[me]);
                    }
                }
                RmgTimer RT1("5-Functional: Exx potential fft");
                ring->Run(G.comm, cstart, ccount);
            }

            RmgTimer RT1("5-Functional: Exx transpose");
            if(gpu_xfer)
            {
                FullToStates(nullptr, tstart, tcount, vnew.data(), pack_rows);
            }
            else
            {
                ring->GetRows(rows.data());
                FullToStates(rows.data(), tstart, tcount, vnew.data());
            }
        }
    }
    catch(const std::exception &e)
    {
        fprintf(stderr, "Exx GPU ring, rank %d (%s precision FFTs, T=%d C=%d batch=%d): %s\n",
                me, use_float_fft ? "single" : "double", T, C, ring->BatchSize(), e.what());
        fflush(stderr);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    delete ring;

    if(ct.exx_filter_fraction < 1.0)
    {
        RmgTimer RT1("5-Functional: Exx filter");
        std::memcpy(psi, &psi[(size_t)nstates * (size_t)pbasis], (size_t)nstates * (size_t)pbasis * sizeof(double));
    }

    // RMS change over the occupied rows and mixing of every row.
    double tvexx_RMS = 0.0;
    for(int r = 0;r < nstates;r++)
        exx_update_row(&vexx[(size_t)r * (size_t)pbasis], &vnew[(size_t)r * (size_t)pbasis], pbasis, r, nocc, tvexx_RMS);

    double rscale = (double)nocc*(double)G.get_GLOBAL_BASIS(1);
    MPI_Allreduce(MPI_IN_PLACE, &tvexx_RMS, 1, MPI_DOUBLE, MPI_SUM, this->G.comm);
    MPI_Allreduce(MPI_IN_PLACE, &tvexx_RMS, 1, MPI_DOUBLE, MPI_SUM, pct.spin_comm);
    vexx_RMS[ct.exx_steps] += sqrt(tvexx_RMS / rscale);
    ct.vexx_rms = vexx_RMS[ct.exx_steps];

    MPI_Barrier(G.comm);
    return true;
}
#endif

// These compute the action of the exact exchange operator on all wavefunctions
// and writes the result into vfile.
template <> void Exxbase<double>::Vexx(double *vexx, bool use_float_fft)
{
    RmgTimer RTF("5-Functional");   // exchange counts in the Functional total
    // Slot vectors of the previous operator for the current orbitals (prev_vexx, mixing, vexx_RMS).
    AceExpand(vexx);
    RmgTimer RT0("5-Functional: Exx potential");
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    if(VexxGammaRing(vexx, use_float_fft)) return;
#endif
    double scale = - 1.0 / (double)pwave->global_basis;
    // occ holds spin occupations in [0,1] for a spin polarized run and [0,2] otherwise.
    double occ_norm = (ct.nspin == 1) ? 0.5 : 1.0;

    int nstates_occ = 0;
    for(int st=0;st < nstates;st++) if(occ[st] > 1.0e-6) nstates_occ = st+1;
    MPI_Allreduce(MPI_IN_PLACE, &nstates_occ, 1, MPI_INT, MPI_MAX, G.comm);

    std::vector<std::complex<double> *> pvec;
    std::vector<std::complex<float> *> wvec;
    pvec.resize(ct.OMP_THREADS_PER_NODE);
    wvec.resize(ct.OMP_THREADS_PER_NODE);

#pragma omp parallel for schedule(static, 1)
    for(int tid=0;tid < ct.OMP_THREADS_PER_NODE;tid++)
    {
#if CUDA_ENABLED
        gpuSetDevice(ct.cu_dev);
#endif
#if HIP_ENABLED
        gpuSetDevice(ct.hip_dev);
#endif
#pragma omp critical(part5)
        {
#if HIP_ENABLED || CUDA_ENABLED
            gpuMallocHost((void **)&pvec[tid], sizeof(std::complex<double>) * pwave->pbasis);
            gpuMallocHost((void **)&wvec[tid], sizeof(std::complex<float>) * pwave->pbasis);
#else
            pvec[tid] = (std::complex<double> *)fftw_malloc(sizeof(std::complex<double>) * pwave->pbasis);
            wvec[tid] = (std::complex<float> *)fftw_malloc(sizeof(std::complex<double>) * pwave->pbasis);
#endif
        }
    }


    int my_rank = G.get_rank();
    int npes = G.get_NPES();

    double *atbuf;
#if HIP_ENABLED || CUDA_ENABLED
    gpuMallocHost((void **)&atbuf, pwave->pbasis*sizeof(double));
#else
    MPI_Alloc_mem(pwave->pbasis*sizeof(double), MPI_INFO_NULL, &atbuf);
#endif
    double *vexx_global = new double[pwave->pbasis]();

    // Write serial wavefunction files. May need to do some numa optimization here at some point
    RmgTimer *RT1 = new RmgTimer("5-Functional: Exx writewfs");
    WriteWfsToSingleFile();
    delete RT1;

    std::string filename = wavefile + "_spin"+std::to_string(pct.spinpe) + "_kpt0";
    serial_fd = open(filename.c_str(), O_RDONLY, (mode_t)0600);
    if(serial_fd < 0)
        throw RmgFatalException() << "Error! Could not open " << filename << " . Terminating.\n";

    MPI_Request req=MPI_REQUEST_NULL;
    MPI_Status mrstatus;
    double tvexx_RMS = 0.0;
    int flag=0;


    // Compute start and stop of inner orbitals
    int start = 0;
    int block = nstates_occ / npes;
    int rem = nstates_occ % npes;
    int stop = 0;
    for(int rank = 0;rank < npes;rank++)
    {
        stop = start + block;
        if(rem)
        {
            stop++;
            rem--;
        }
        if(rank == my_rank) break;
        start = stop;
    }


    // Read block of inner orbitals into array for reuse
    size_t jlength = (size_t)(stop - start) * (size_t)pwave->pbasis;
    double *jpsi = new double[jlength];
    lseek(serial_fd, (off_t)start * (off_t)pwave->pbasis * sizeof(double), SEEK_SET);
    size_t bytes_read = read(serial_fd, jpsi, jlength*sizeof(double));
    if(bytes_read < 0)
    {
        throw RmgFatalException() << "error in Vexx outer read = " << "\n";
    }


    // Set up outer orbitals with readahead
    size_t rah = 8;
    size_t length = rah * (size_t)pwave->pbasis * sizeof(double);
    readahead(serial_fd, 0, length);
    lseek(serial_fd, 0, SEEK_SET);
    double *psi_ibuf=new double[rah*pwave->pbasis];

    for(int i=0;i < nstates;i++)
    {

        if(!(i%rah))
        {
            size_t bytes_read = read(serial_fd, psi_ibuf, rah*pwave->pbasis * sizeof(double));
            if(bytes_read < 0)
            {
                throw RmgFatalException() << "error in Vexx inner read." << "\n";
            }
        }
        readahead(serial_fd, (off_t)(i+rah)*pwave->pbasis*sizeof(double), length);
        double *psi_i = psi_ibuf + (i%rah) * pwave->pbasis;
        RmgTimer *RT1 = new RmgTimer("5-Functional: Exx potential fft");
#pragma omp parallel for schedule(dynamic)
        for(int j = start;j < stop;j++)
        {
#if CUDA_ENABLED
            gpuSetDevice(ct.cu_dev);
#endif
#if HIP_ENABLED
            gpuSetDevice(ct.hip_dev);
#endif
            int omp_tid = omp_get_thread_num();
#pragma omp critical(part6)
            if(i > 0) MPI_Test(&req, &flag, &mrstatus);

            double *p = (double *)pvec[omp_tid];
            double *psi_j = &jpsi[(size_t)(j-start)*(size_t)pwave->pbasis];
            double wj = scale * occ_norm * occ[j];

            if(use_float_fft)
            {
                float *w = (float *)wvec[omp_tid];
                fftpair_gamma(psi_i, psi_j, p, w, gfac, vexx_global);
#pragma omp critical(part3)
                {
                    for(size_t idx = 0;idx < (size_t)pwave->pbasis;idx++) 
                        vexx_global[idx] += wj * w[idx] * psi_j[idx];
                }
            }
            else
            {
                double *w = (double *)wvec[omp_tid];
                fftpair_gamma(psi_i, psi_j, p, w, gfac, vexx_global);
#pragma omp critical(part4)
                {
                    for(size_t idx = 0;idx < (size_t)pwave->pbasis;idx++) 
                        vexx_global[idx] += wj * p[idx] * psi_j[idx];
                }
            }
        }

        delete RT1;

        // We wait for communication from previous row to finish and then copy it into place
        MPI_Wait(&req, &mrstatus);
        // Row i-1 has arrived: RMS change (occupied rows) and mixing.
        if(i) exx_update_row(&vexx[(size_t)(i-1) * (size_t)pbasis], atbuf, pbasis, i-1, nstates_occ, tvexx_RMS);

        // Remap so we can use MPI_Reduce_scatter
        Remap(vexx_global, atbuf);

        // Zero out vexx_global so it can be used for accumulation in the next iteration of the loop.
        std::fill(vexx_global, vexx_global + pwave->pbasis, 0.0);
        MPI_Ireduce_scatter(MPI_IN_PLACE, atbuf, recvcounts.data(), MPI_DOUBLE, MPI_SUM, G.comm, &req);
    }

    delete [] psi_ibuf;
    delete [] jpsi;

    // Wait for last transfer to finish and then copy data to correct location
    MPI_Wait(&req, &mrstatus);
    exx_update_row(&vexx[(size_t)(nstates-1) * (size_t)pbasis], atbuf, pbasis, nstates-1, nstates_occ, tvexx_RMS);

    scale = (double)nstates_occ*(double)G.get_GLOBAL_BASIS(1);
    MPI_Allreduce(MPI_IN_PLACE, &tvexx_RMS, 1, MPI_DOUBLE, MPI_SUM, this->G.comm);
    MPI_Allreduce(MPI_IN_PLACE, &tvexx_RMS, 1, MPI_DOUBLE, MPI_SUM, pct.spin_comm);
    vexx_RMS[ct.exx_steps] += sqrt(tvexx_RMS / scale);
    ct.vexx_rms = vexx_RMS[ct.exx_steps];

    MPI_Barrier(G.comm);
    close(serial_fd);

    delete [] vexx_global;
#if HIP_ENABLED || CUDA_ENABLED
    gpuFreeHost(atbuf);
#else
    MPI_Free_mem(atbuf);
#endif

    for(int tid=0;tid < ct.OMP_THREADS_PER_NODE;tid++)
    {
#if SYCL_ENABLED && RMG_SYCL_PW_FFT
        pwave->queues[tid].wait();
#endif
#if HIP_ENABLED || CUDA_ENABLED
        gpuFreeHost(wvec[tid]);
        gpuFreeHost(pvec[tid]);
#else
        fftw_free(wvec[tid]);
        fftw_free(pvec[tid]);
#endif
    }

}



// ---------------------------------------------------------------------------------------------------
// Adaptively compressed exchange (ACE; L. Lin, J. Chem. Theory Comput. 12, 2242 (2016)).
//
// After Vexx, W = V_x Psi holds the exchange vectors of the current orbitals (one per state). With the
// grid inner product <a|b> = vel sum conj(a) b, M = Psi^H W is Hermitian and negative definite, and
//     V_ACE = W M^-1 W^H = -xi xi^H,   xi = W C,   C = U Lambda^-1/2,   -M = U Lambda U^H
// reproduces V_ACE psi_i = W_i on every current orbital and is a Hermitian operator on everything else.
// The eigendecomposition (instead of a Cholesky factor) turns the transform into one GEMM and lets
// near-singular directions be dropped. C is computed on grid rank 0 and broadcast, so every rank of
// the grid applies exactly the same operator.

namespace {
// Eigenvectors (in place, column major) and ascending eigenvalues of a Hermitian n x n matrix.
int ace_eig(int n, double *a, double *ev)
{
    int info = 0, lwork = -1;
    double wq = 0.0;
    dsyev((char *)"V", (char *)"L", &n, a, &n, ev, &wq, &lwork, &info);
    lwork = std::max(1, (int)wq);
    std::vector<double> work(lwork);
    dsyev((char *)"V", (char *)"L", &n, a, &n, ev, work.data(), &lwork, &info);
    return info;
}
int ace_eig(int n, std::complex<double> *a, double *ev)
{
    int info = 0, lwork = -1;
    std::complex<double> wq = 0.0;
    std::vector<double> rwork(std::max(1, 3 * n - 2));
    zheev((char *)"V", (char *)"L", &n, a, &n, ev, &wq, &lwork, rwork.data(), &info);
    lwork = std::max(1, (int)std::real(wq));
    std::vector<std::complex<double>> work(lwork);
    zheev((char *)"V", (char *)"L", &n, a, &n, ev, work.data(), &lwork, rwork.data(), &info);
    return info;
}
inline double ace_conj(double x) { return x; }
inline std::complex<double> ace_conj(const std::complex<double> &x) { return std::conj(x); }
}

template void Exxbase<double>::AceBuild(double *);
template void Exxbase<std::complex<double>>::AceBuild(std::complex<double> *);
template <class T> void Exxbase<T>::AceBuild(T *vexx)
{
    RmgTimer RTF("5-Functional");   // exchange counts in the Functional total
    if(ct.exx_ace_active) return;
    RmgTimer RT0("5-Functional: Exx ACE");
    const bool is_cmplx = (typeid(T) == typeid(std::complex<double>));
    const int factor = is_cmplx ? 2 : 1;
    const int nk = is_cmplx ? ct.num_kpts_pe : 1;
    const int n = nstates;
    const int len = ct.noncoll_factor * pbasis;
    const double vel = this->L.get_omega() / (double)this->G.get_GLOBAL_BASIS(1);
    char *trans_a = is_cmplx ? (char *)"c" : (char *)"t";
    char *trans_n = (char *)"n";
    T one(1.0), zero(0.0), tvel(vel);

    // Coefficients of every k-point first, so that a failure leaves all of vexx untouched.
    std::vector<T> Call((size_t)nk * (size_t)n * (size_t)n);
    std::vector<T> M((size_t)n * (size_t)n);
    std::vector<double> ev(n);
    int ok = 1, ndrop_max = 0;
    for(int ik = 0;ik < nk && ok;ik++)
    {
        T *psik = &psi[(size_t)ik * (size_t)ct.max_states * (size_t)len];
        T *W = &vexx[(size_t)ik * (size_t)ct.run_states * (size_t)len];
        // M(i,j) = <psi_i|W_j>
        rmg::gemm(trans_a, trans_n, n, n, len, tvel, psik, len, W, len, zero, M.data(), n);
        rmg::block_allreduce((double *)M.data(), (size_t)n * (size_t)n * (size_t)factor, this->G.comm);
        T *C = &Call[(size_t)ik * (size_t)n * (size_t)n];
        int info[2] = {0, 0};
        if(this->G.get_rank() == 0)
        {
            // A = -(M + M^H)/2, positive definite in exact arithmetic.
            for(int j = 0;j < n;j++)
                for(int i = 0;i < n;i++)
                    C[i + (size_t)j * n] = -0.5 * (M[i + (size_t)j * n] + ace_conj(M[j + (size_t)i * n]));
            info[0] = ace_eig(n, C, ev.data());
            double evmax = ev[n - 1];
            if(info[0] == 0 && evmax > 0.0)
            {
                // Directions with relative weight below 1e-12 carry no exchange worth keeping and would
                // only amplify noise: drop them (their columns of C are zero).
                for(int j = 0;j < n;j++)
                {
                    double s = (ev[j] > 1.0e-12 * evmax) ? 1.0 / std::sqrt(ev[j]) : 0.0;
                    if(s == 0.0) info[1]++;
                    for(int i = 0;i < n;i++) C[i + (size_t)j * n] *= s;
                }
            }
            else
            {
                if(info[0] == 0) info[0] = -1;
            }
        }
        MPI_Bcast(info, 2, MPI_INT, 0, this->G.comm);
        if(info[0] != 0) { ok = 0; break; }
        ndrop_max = std::max(ndrop_max, info[1]);
        MPI_Bcast((double *)C, n * n * factor, MPI_DOUBLE, 0, this->G.comm);
    }

    // ct.exx_ace_active selects the charge mixing (Broyden reduces over pct.spin_comm) and must be the
    // same in every spin channel and k-point group: one that fell back to linear mixing while another
    // ran Broyden would leave the other waiting in Broyden's spin reduction.
    MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, pct.spin_comm);
    MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, pct.kpsub_comm);
    if(!ok)
    {
        rmg::printlog("Exx ACE: exchange matrix is not negative definite here or in another spin channel or k-point group; "
                      "keeping the exchange vectors for this step.\n");
        return;
    }

    // xi = W C, k-point by k-point.
    std::vector<T> tmp((size_t)len * (size_t)n);
    for(int ik = 0;ik < nk;ik++)
    {
        T *W = &vexx[(size_t)ik * (size_t)ct.run_states * (size_t)len];
        rmg::gemm(trans_n, trans_n, len, n, n, one, W, len, &Call[(size_t)ik * (size_t)n * (size_t)n], n, zero, tmp.data(), len);
        std::memcpy(W, tmp.data(), (size_t)len * (size_t)n * sizeof(T));
    }
    if(ndrop_max) rmg::printlog("Exx ACE: dropped %d near-singular directions.\n", ndrop_max);
    ct.exx_ace_active = true;
}

template void Exxbase<double>::AceExpand(double *);
template void Exxbase<std::complex<double>>::AceExpand(std::complex<double> *);
template <class T> void Exxbase<T>::AceExpand(T *vexx)
{
    RmgTimer RTF("5-Functional");   // exchange counts in the Functional total
    if(!ct.exx_ace_active) return;
    RmgTimer RT0("5-Functional: Exx ACE");
    const bool is_cmplx = (typeid(T) == typeid(std::complex<double>));
    const int factor = is_cmplx ? 2 : 1;
    const int nk = is_cmplx ? ct.num_kpts_pe : 1;
    const int n = nstates;
    const int len = ct.noncoll_factor * pbasis;
    const double vel = this->L.get_omega() / (double)this->G.get_GLOBAL_BASIS(1);
    char *trans_a = is_cmplx ? (char *)"c" : (char *)"t";
    char *trans_n = (char *)"n";
    T zero(0.0), tvel(vel), mone(-1.0);

    std::vector<T> O((size_t)n * (size_t)n), tmp((size_t)len * (size_t)n);
    for(int ik = 0;ik < nk;ik++)
    {
        T *psik = &psi[(size_t)ik * (size_t)ct.max_states * (size_t)len];
        T *xi = &vexx[(size_t)ik * (size_t)ct.run_states * (size_t)len];
        // O(k,j) = <xi_k|psi_j>, then vexx_j = -sum_k xi_k O(k,j)
        rmg::gemm(trans_a, trans_n, n, n, len, tvel, xi, len, psik, len, zero, O.data(), n);
        rmg::block_allreduce((double *)O.data(), (size_t)n * (size_t)n * (size_t)factor, this->G.comm);
        rmg::gemm(trans_n, trans_n, len, n, n, mone, xi, len, O.data(), n, zero, tmp.data(), len);
        std::memcpy(xi, tmp.data(), (size_t)len * (size_t)n * sizeof(T));
    }
    ct.exx_ace_active = false;
}

template <> double Exxbase<double>::Exxenergy(double *vexx)
{
    RmgTimer RTF("5-Functional");   // exchange counts in the Functional total
    AceExpand(vexx);
    double energy = 0.0;
    for(int st=0;st < nstates;st++)
    {
        double scale = 0.5 * occ[st];
        for(int i=0;i < pbasis;i++) energy += scale*vexx[st*pbasis + i]*psi[st*pbasis + i];
    }
    energy = ct.exx_fraction*energy * this->L.get_omega() / (double)this->G.get_GLOBAL_BASIS(1);
    MPI_Allreduce(MPI_IN_PLACE, &energy, 1, MPI_DOUBLE, MPI_SUM, this->G.comm);
    MPI_Allreduce(MPI_IN_PLACE, &energy, 1, MPI_DOUBLE, MPI_SUM, pct.spin_comm);


    return energy;
}

template <> double Exxbase<std::complex<double>>::Exxenergy(std::complex<double> *vexx)
{
    RmgTimer RTF("5-Functional");   // exchange counts in the Functional total
    AceExpand(vexx);
    double energy = 0.0;
    for(int ik = 0; ik < ct.num_kpts_pe; ik++)
    {
        int ik_glob = ik + pct.kstart;
        for(int st=0;st < nstates;st++)
        {
            double scale = 0.5 * occ_k[(size_t)ik_glob*nstates + st] * ct.kp[ik_glob].kweight;
            // Both spinor components with spin-orbit (ct.noncoll_factor of them per state).
            size_t len = (size_t)ct.noncoll_factor * (size_t)pbasis;
            const std::complex<double> *vs = &vexx[((size_t)ik * (size_t)ct.run_states + (size_t)st) * len];
            const std::complex<double> *ps = &psi[((size_t)ik * (size_t)ct.max_states + (size_t)st) * len];
            for(size_t i=0;i < len;i++)
                energy += scale*std::real(vs[i]*std::conj(ps[i]));
        }
    }
    energy = ct.exx_fraction*energy * this->L.get_omega() / (double)this->G.get_GLOBAL_BASIS(1);
    MPI_Allreduce(MPI_IN_PLACE, &energy, 1, MPI_DOUBLE, MPI_SUM, this->G.comm);
    MPI_Allreduce(MPI_IN_PLACE, &energy, 1, MPI_DOUBLE, MPI_SUM, pct.spin_comm);
    MPI_Allreduce(MPI_IN_PLACE, &energy, 1, MPI_DOUBLE, MPI_SUM, pct.kpsub_comm);

    return energy;
}

template <> int Exxbase<double>::VxxIntChol(std::vector<double> &mat, std::vector<double> &CholVec, int cmax, int nst_occ)
{

    double tol = 1.0e-5;
    std::vector<double> m_diag, m_appr, m_nu0, delta;
    int nst2 = nst_occ * nst_occ;
    int nst2_perpe = (nst2 + pct.grid_npes-1) /pct.grid_npes;
    int nu, ione = 1;
    m_diag.resize(nst2_perpe);
    m_nu0.resize(nst2_perpe);
    m_appr.assign(nst2_perpe, 0.0);
    delta.assign(nst2_perpe * pct.grid_npes, 0.0);


    for(int i =0; i<nst2; i++) 
    {
        int i_dist = i - nst2_perpe * pct.gridpe;
        if(i_dist >= 0 && i_dist < nst2_perpe)
        {
            m_diag[i_dist] = mat[i*nst2_perpe+i_dist];
            delta[i] = mat[i*nst2_perpe+i_dist];
        }
    }

    MPI_Allreduce(MPI_IN_PLACE, delta.data(), nst2, MPI_DOUBLE, MPI_SUM, pct.grid_comm);

    nu = 0;
    double delta_max = 0.0;
    for(int i =0; i<nst2; i++) 
    {
        if(delta_max < std::abs(delta[i])) 
        {
            delta_max = std::abs(delta[i]);
            nu = i;
        }
    }

    delta_max = 1.0/std::sqrt(delta_max);

    dcopy(&nst2_perpe, &mat.data()[nu * nst2_perpe], &ione, CholVec.data(), &ione);
    dscal(&nst2_perpe, &delta_max, CholVec.data(), &ione);

    int ic;
    double *CholVecNu = new double[cmax * nst_occ];
    for(ic= 0; ic < cmax * nst_occ - 1; ic++)
    {
        for(int i = 0; i < nst2_perpe * pct.grid_npes; i++) delta[i] = 0.0;

        for(int i = 0; i < nst2_perpe; i++)
        {
            m_appr[i] += CholVec[ic*nst2_perpe + i] * MyConj(CholVec[ic*nst2_perpe+i]);
            delta[i + pct.gridpe * nst2_perpe] = m_appr[i] - m_diag[i];
        }

        MPI_Allreduce(MPI_IN_PLACE, delta.data(), nst2, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
        delta_max = 0.0;
        for(int i =0; i<nst2; i++) 
        {
            //            printf("\n  aaa %d %d %f ", ic, i, m_diag[i]-m_appr[i]);
            if(delta_max < std::abs(delta[i]))
            {
                delta_max = std::abs(delta[i]);
                nu = i;
            }
        }

        if(ct.verbose && pct.gridpe == 0) printf("\n delta_max %d %d %f\n", ic, nu, delta_max);
        if(delta_max < tol) break;
        delta_max = std::sqrt(delta_max);

        int root = nu/nst2_perpe;
        if(pct.gridpe == root)
        {
            for(int ics = 0; ics < ic+1; ics++)
                CholVecNu[ics] = CholVec[ics * nst2_perpe + nu % nst2_perpe];
        }

        MPI_Bcast(CholVecNu, ic+1, MPI_DOUBLE, root, pct.grid_comm);

        for(int i =0; i<nst2_perpe; i++) m_nu0[i] = 0.0;
        for(int ics = 0; ics < ic+1; ics++)
        {
            for(int i =0; i<nst2_perpe; i++)
            {
                m_nu0[i] += MyConj(CholVecNu[ics]) * CholVec[ics * nst2_perpe + i];
            }
        } 

        for(int i =0; i<nst2_perpe; i++)
        {

            CholVec[(ic+1) * nst2_perpe + i] = (mat[nu * nst2_perpe  + i] - m_nu0[i])/delta_max;
        }

    }



    CholVec.erase(CholVec.begin()+(ic+1)*nst2_perpe, CholVec.end());

    return ic+1;

}
template <> int Exxbase<std::complex<double>>::VxxIntChol(
        std::vector<std::complex<double>> &ExxI, std::vector<std::complex<double>> &CholVec, 
        int cmax, int nstates_occ)
{
    return 0;
}

template <> void Exxbase<std::complex<double>>::Vexx_integrals_block(FILE *fp, int ij_start, int ij_end, int kl_start, int kl_end)
{
}
template <> void Exxbase<double>::Vexx_integrals_block(FILE *fp,  int ij_start, int ij_end, int kl_start, int kl_end)
{

    double beta = 0.0;

    char *trans_a = "t";
    char *trans_n = "n";

    RmgTimer *RT0 = new RmgTimer("5-Functional: Exx: kl");

    // calculate kl pairs
    for(int kl = kl_start; kl < kl_end; kl++)
    {
        int ie = kl- kl_start;
        int k = wf_pairs[kl].first;
        int l = wf_pairs[kl].second;
        double *psi_k = (double *)&psi_s[k*pwave->pbasis];
        double *psi_l = (double *)&psi_s[l*pwave->pbasis];
        for(size_t idx=0;idx < pwave->pbasis;idx++) kl_pair[ie*pwave->pbasis + idx] = psi_k[idx]*psi_l[idx];
    }

    delete RT0;
    // Now compute integrals for (i, j, k, l)

    int ij_length = ij_end - ij_start;
    int kl_length = kl_end - kl_start;
    // Now matrix multiply to produce a block of (1,jblocks, 1, nstates_occ) results
    RT0 = new RmgTimer("5-Functional: Exx: gemm");
    alpha = L.get_omega() / ((double)(G.get_NX_GRID(1) * G.get_NY_GRID(1) * G.get_NZ_GRID(1)));
    rmg::gemm(trans_a, trans_n, ij_length, kl_length, pwave->pbasis, alpha, ij_pair, pwave->pbasis, kl_pair, pwave->pbasis, beta, Exxints, ij_length);
    delete RT0;
    int pairsize = ij_length * kl_length;
    RT0 = new RmgTimer("5-Functional: Exx: reduce");

    MPI_Allreduce(Exxints, Summedints, pairsize, MPI_DOUBLE, MPI_SUM, LG->comm);
    MPI_Barrier(LG->comm);
    delete RT0;

    RT0 = new RmgTimer("5-Functional: Exx: print");
    size_t nst2 = ct.qmc_nband * ct.qmc_nband;
    int nst2_perpe = (nst2 + pct.grid_npes-1) /pct.grid_npes;
    for(int ij = ij_start; ij < ij_end; ij++)
    {
        int ic = ij - ij_start;
        int i = wf_pairs[ij].first;
        int j = wf_pairs[ij].second;
        for(int kl = kl_start; kl < kl_end; kl++)
        {
            int ie = kl- kl_start;
            int k = wf_pairs[kl].first;
            int l = wf_pairs[kl].second;

            if(ct.ExxIntChol && mode == EXX_DIST_FFT)
            {

                int ij = i * ct.qmc_nband + j;
                int ji = j * ct.qmc_nband + i;
                int ij_dist = i * ct.qmc_nband + j - nst2_perpe * pct.gridpe;
                int ji_dist = j * ct.qmc_nband + i - nst2_perpe * pct.gridpe;

                int kl = k * ct.qmc_nband + l;
                int lk = l * ct.qmc_nband + k;
                int kl_dist = k * ct.qmc_nband + l - nst2_perpe * pct.gridpe;
                int lk_dist = l * ct.qmc_nband + k - nst2_perpe * pct.gridpe;

                if(ij_dist >= 0 && ij_dist < nst2_perpe)
                {
                    ExxInt[lk * nst2_perpe + ij_dist] = Summedints[ie * ij_length + ic];
                    ExxInt[kl * nst2_perpe + ij_dist] = Summedints[ie * ij_length + ic];
                }

                if(ji_dist >= 0 && ji_dist < nst2_perpe)
                {
                    ExxInt[lk * nst2_perpe + ji_dist] = Summedints[ie * ij_length + ic];
                    ExxInt[kl * nst2_perpe + ji_dist] = Summedints[ie * ij_length + ic];
                }

                if(kl_dist >= 0 && kl_dist < nst2_perpe)
                {
                    ExxInt[ij * nst2_perpe + kl_dist] = Summedints[ie * ij_length + ic];
                    ExxInt[ji * nst2_perpe + kl_dist] = Summedints[ie * ij_length + ic];
                }

                if(lk_dist >= 0 && lk_dist < nst2_perpe)
                {
                    ExxInt[ij * nst2_perpe + lk_dist] = Summedints[ie * ij_length + ic];
                    ExxInt[ji * nst2_perpe + lk_dist] = Summedints[ie * ij_length + ic];
                }
            }
            else if(ct.ExxIntChol && mode == EXX_LOCAL_FFT)
            {

                int idx = (i * ct.qmc_nband+j) * ct.qmc_nband * ct.qmc_nband + k * ct.qmc_nband + l;
                ExxInt[idx]  = Summedints[ie * ij_length + ic];
                idx = (j * ct.qmc_nband+i) * ct.qmc_nband * ct.qmc_nband + k * ct.qmc_nband + l;
                ExxInt[idx]  = Summedints[ie * ij_length + ic];
                idx = (i * ct.qmc_nband+j) * ct.qmc_nband * ct.qmc_nband + l * ct.qmc_nband + k;
                ExxInt[idx]  = Summedints[ie * ij_length + ic];
                idx = (j * ct.qmc_nband+i) * ct.qmc_nband * ct.qmc_nband + l * ct.qmc_nband + k;
                ExxInt[idx]  = Summedints[ie * ij_length + ic];

                idx = (k * ct.qmc_nband+l) * ct.qmc_nband * ct.qmc_nband + i * ct.qmc_nband + j;
                ExxInt[idx]  = Summedints[ie * ij_length + ic];
                idx = (k * ct.qmc_nband+l) * ct.qmc_nband * ct.qmc_nband + j * ct.qmc_nband + i;
                ExxInt[idx]  = Summedints[ie * ij_length + ic];
                idx = (l * ct.qmc_nband+k) * ct.qmc_nband * ct.qmc_nband + i * ct.qmc_nband + j;
                ExxInt[idx]  = Summedints[ie * ij_length + ic];
                idx = (l * ct.qmc_nband+k) * ct.qmc_nband * ct.qmc_nband + j * ct.qmc_nband + i;
                ExxInt[idx]  = Summedints[ie * ij_length + ic];
            }

            else if(LG->get_rank()==0 && kl >= ij)fprintf(fp, "%14.8e %d %d %d %d\n", Summedints[ie * ij_length + ic], i, j, k, l);
        }
    }

    delete RT0;
}

// This computes exact exchange integrals
// and writes the result into vfile.
template <> void Exxbase<double>::Vexx_integrals(std::string &vfile)
{
    RmgTimer RTF("5-Functional");   // exchange counts in the Functional total

    double scale = 1.0 / (double)pwave->global_basis;


    if(ct.ExxIntChol)
    {
        // std::string filename = wavefile + "ExxInt" + "_spin"+std::to_string(pct.spinpe);
        //  exxint_fd = open(filename.c_str(), O_RDWR|O_CREAT|O_TRUNC, (mode_t)0600);
        //  if(exxint_fd < 0)
        //      throw RmgFatalException() << "Error! Could not open " << filename << " . Terminating.\n";

        //  size_t length = nstates_occ * nstates_occ * nstates_occ * nstates_occ *sizeof(double);
        //  ExxInt = (double *)mmap(NULL, length, PROT_READ, MAP_PRIVATE, exxint_fd, 0);

        size_t nst2 = ct.qmc_nband * ct.qmc_nband;
        size_t nst2_perpe = (nst2 + pct.grid_npes -1)/pct.grid_npes;
        size_t length = nst2 * nst2_perpe;
        if(mode == EXX_LOCAL_FFT)
            length = nst2 * nst2;
        ExxInt.resize(length, 0.0);
        length = ct.qmc_nband * ct.exxchol_max * nst2_perpe;
        ExxCholVec.resize(length);

    }
    RmgTimer RT0("5-Functional: Exx integrals");

    for(int i=0;i < ct.qmc_nband;i++)
    {
        for(int j=i;j < ct.qmc_nband;j++)
        {
            wf_pairs.push_back(std::make_pair(i, j));
        }
    }

    //block_size = 16;
    int num_blocks = (wf_pairs.size() + block_size -1)/block_size;


    // The wave function array is always at least double the number of states so use
    // the upper part for storage of our kl pairs

    kl_pair = new double[block_size * pwave->pbasis];
    ij_pair = new double[block_size * pwave->pbasis];

    Exxints = new double[block_size * block_size];
    Summedints = new double[block_size * block_size];

    wf_fft = new std::complex<double> [pwave->pbasis];


    char *buf=NULL;
    FILE *fp=NULL;
    if(LG->get_rank()==0 && (!ct.ExxIntChol) )
    {
        int rank = G.get_rank();
        size_t size = 1<<18;
        buf = new char[size];
        std::string filename = vfile + "_spin"+std::to_string(pct.spinpe)+".fcidump_"+std::to_string(rank);
        fp= fopen(filename.c_str(), "w");
        if(int nn = setvbuf (fp, buf, _IOFBF, size) != 0) printf("\n failed buff %d\n", nn);

        if(rank == 0)
        {
            fprintf(fp, "&FCI\n");
            fprintf(fp, "NORB=%d,\n", ct.qmc_nband);
            fprintf(fp, "NELEC=%d,\n", (int)(ct.nel+1.0e-6));
            int ms2 = pct.spinpe;
            if(ct.spin_flag && pct.spinpe == 0) ms2 = -1;
            fprintf(fp, "MS2=%d,\n", ms2);
            fprintf(fp, "\n&END\n");
        }
    }

    std::vector<int> blocks_in_thispe;

    if(mode == EXX_DIST_FFT)
    {
        for(int ib =0; ib < num_blocks; ib++)
            blocks_in_thispe.push_back(ib);
    }
    else
    {
        std::string filename = wavefile + "_spin"+std::to_string(pct.spinpe) + "_kpt0";
        serial_fd = open(filename.c_str(), O_RDONLY, (mode_t)0600);
        if(serial_fd < 0)
            throw RmgFatalException() << "Error! Could not open " << filename << " . Terminating.\n";

        size_t length = nstates * pwave->pbasis *sizeof(double);
        psi_s = (double *)mmap(NULL, length, PROT_READ, MAP_PRIVATE, serial_fd, 0);

        MPI_Barrier(G.comm);

        int npes = G.get_NPES();
        int rank = G.get_rank();
        //   first npes blocks assigned to processor 0,1,2,... npes-1
        //  second npes blocks assigned to processor npes-1, npes-2, ... 2, 1, 0
        // thus wuill balance the blocks on each processor
        for(int ib =0; ib < num_blocks; ib++)
        {
            int ibb = ib%(2*npes);
            if(ibb == rank) 
            {
                blocks_in_thispe.push_back(ib);
            }
            else if( (ibb >= npes) && (npes - 1 - ibb%npes == rank) )
            {

                blocks_in_thispe.push_back(ib);
            }

        }

    }

    for(std::vector<int>::iterator it = blocks_in_thispe.begin(); it != blocks_in_thispe.end(); it++)
    {
        int ib = *it;
        int ij_start = ib * block_size;
        int ij_end = (ib+1) * block_size;
        if ((size_t)ij_end > wf_pairs.size()) ij_end = wf_pairs.size();
        RmgTimer *RT1 = new RmgTimer("5-Functional: Exx: ij+fft");
        for(int ij = ij_start; ij < ij_end; ij++)
        {

            int ic = ij - ij_start;
            int i = wf_pairs[ij].first;
            int j = wf_pairs[ij].second;
            double *psi_i = (double *)&psi_s[i*pwave->pbasis];
            double *psi_j = (double *)&psi_s[j*pwave->pbasis];
            fftpair(psi_i, psi_j, wf_fft, gfac);

            // store (i,j) fft pair in ij_pair
            // forward and then backward fft should not have the scale, Wenchang
            for(size_t idx=0;idx < pwave->pbasis;idx++) ij_pair[ic * pwave->pbasis + idx] = scale * std::real(wf_fft[idx]);

        }
        delete RT1;

        for(int ic = ib; ic < num_blocks; ic++)
        {

            int kl_start = ic * block_size;
            int kl_end = (ic+1) * block_size;
            if ((size_t)kl_end > wf_pairs.size()) kl_end = wf_pairs.size();
            Vexx_integrals_block(fp, ij_start, ij_end, kl_start, kl_end);
        }
    }

    if(LG->get_rank()==0 && (!ct.ExxIntChol) )
    {
        fclose(fp);
        delete []buf;
    }


    delete [] ij_pair;
    delete [] kl_pair;
    delete [] Exxints;
    delete [] Summedints;
    delete [] wf_fft;

    if(ct.ExxIntChol)
    {
        int length = ExxInt.size();
        size_t nst2 = ct.qmc_nband * ct.qmc_nband;
        size_t nst2_perpe = (nst2 + pct.grid_npes -1)/pct.grid_npes;
        if(mode == EXX_LOCAL_FFT)
        {
            MPI_Allreduce(MPI_IN_PLACE, ExxInt.data(), length, MPI_DOUBLE, MPI_SUM, pct.grid_comm);

            std::vector<double> ExxIntGlob;
            ExxIntGlob = ExxInt;
            ExxInt.resize(nst2 * nst2_perpe);

            for(size_t i = 0; i < nst2; i++)
            {
                for(size_t j = 0; j < nst2_perpe; j++)
                {
                    size_t j_glob = pct.gridpe * nst2_perpe + j;
                    if( j_glob < nst2)
                        ExxInt[i * nst2_perpe + j] = ExxIntGlob[i* nst2 + j_glob];
                }
            }

        }
        Nchol = VxxIntChol(ExxInt, ExxCholVec, ct.exxchol_max, ct.qmc_nband);
        std::vector<double> eigs;

        eigs.resize(ct.qmc_nband, 0.0);
        for(int st = 0; st < ct.qmc_nband; st++)
        {
            eigs[st] = ct.kp[0].eigs[st];
        }


        std::vector<double> ExxCholVecGlob;
        ExxCholVecGlob.resize(Nchol * nst2, 0.0);
        for(int i = 0; i < Nchol; i++)
        {
            for(size_t j = 0; j < nst2_perpe; j++)
            {
                size_t j_glob = pct.gridpe * nst2_perpe + j;
                if(j_glob < nst2 )
                    ExxCholVecGlob[j_glob * Nchol + i] = ExxCholVec[i * nst2_perpe + j];

            }
        }

        length = Nchol * nst2;
        MPI_Allreduce(MPI_IN_PLACE, ExxCholVecGlob.data(), length, MPI_DOUBLE, MPI_SUM, pct.grid_comm);

        if(pct.worldrank == 0)
        {
            //WriteForAFQMC(ct.qmc_nband, Nchol, nstates_occ, nstates_occ, eigs, ExxCholVecGlob, Hcore);
            WriteForAFQMC_gamma2complex(vfile, ct.qmc_nband, Nchol, ct.qmc_nband, ct.qmc_nband, eigs, ExxCholVecGlob, Hcore, Hcore_kin);
        }


    }

    if(mode == EXX_LOCAL_FFT)
    {
        close(serial_fd);
        size_t length = nstates * pwave->pbasis * sizeof(double);
        munmap(psi_s, length);
    }

}

template <> void Exxbase<std::complex<double>>::Vexx_integrals(std::string &hdf_filename)
{
    RmgTimer RTF("5-Functional");   // exchange counts in the Functional total
    double tol = 1.0e-5;
    int my_rank = G.get_rank();
    if(!ct.ExxIntChol){
        throw RmgFatalException() << 
            "Exx integrals  only support Cholesky decomposition for kpoint \n";
    }

    if( mode == EXX_DIST_FFT)
    {
        throw RmgFatalException() << 
            "Exx integrals for kpoint only support Local fft  \n";
    }
    double_2d_array Qpts;
    int_2d_array QKtoK2;
    std::vector<int> kminus;
    int nkpts = ct.klist.num_k_all;
    Qpts.resize(boost::extents[nkpts][3]);
    QKtoK2.resize(boost::extents[nkpts][nkpts]);
    kminus.resize(nkpts, -1);

    //  define Qpts = k - k0
    for(int iq = 0; iq < nkpts; iq++){
        Qpts[iq][0] = ct.klist.k_all_xtal[iq][0] - ct.klist.k_all_xtal[0][0];
        Qpts[iq][1] = ct.klist.k_all_xtal[iq][1] - ct.klist.k_all_xtal[0][1];
        Qpts[iq][2] = ct.klist.k_all_xtal[iq][2] - ct.klist.k_all_xtal[0][2];
    }

    // find tghe -Q inde    ox

    double qk[3];
    for(int iq = 0; iq < nkpts; iq++){
        for(int iqm = 0; iqm < nkpts; iqm++){
            qk[0] = Qpts[iq][0] + Qpts[iqm][0];
            qk[1] = Qpts[iq][1] + Qpts[iqm][1];
            qk[2] = Qpts[iq][2] + Qpts[iqm][2];
            qk[0] -= std::round(qk[0]);
            qk[1] -= std::round(qk[1]);
            qk[2] -= std::round(qk[2]);

            if(abs(qk[0]) + abs(qk[1]) + abs(qk[2]) < tol) {
                if(kminus[iq] >= 0) {
                    throw RmgFatalException() << "Multiple -Q found " << " . Terminating.\n";
                }
                kminus[iq] = iqm;
            }
        }
        if(kminus[iq] < 0)  {
            throw RmgFatalException() << "no -Q found " << " . Terminating.\n";
        }
    }

    for(int iq = 0; iq < nkpts; iq++){
        for(int k1 = 0; k1 < nkpts; k1++){
            QKtoK2[iq][k1] = -1;
            for(int k2 = 0; k2 < nkpts; k2++){

                qk[0] = ct.klist.k_all_xtal[k1][0] - ct.klist.k_all_xtal[k2][0] - Qpts[iq][0];
                qk[1] = ct.klist.k_all_xtal[k1][1] - ct.klist.k_all_xtal[k2][1] - Qpts[iq][1];
                qk[2] = ct.klist.k_all_xtal[k1][2] - ct.klist.k_all_xtal[k2][2] - Qpts[iq][2];
                qk[0] -= std::round(qk[0]);
                qk[1] -= std::round(qk[1]);
                qk[2] -= std::round(qk[2]);
                if(abs(qk[0]) + abs(qk[1]) + abs(qk[2]) < tol) {
                    if(QKtoK2[iq][k1] >= 0) {
                        throw RmgFatalException() << "Q, k1, k2 not unique, use regular kmesh " << " . Terminating.\n";
                    }
                    QKtoK2[iq][k1] = k2;
                }

            }

            if(QKtoK2[iq][k1] < 0) {
                throw RmgFatalException() << "no Q, k1,k2 found " << " . Terminating.\n";
            }

        }
    }

    hid_t h5file = 0;
    hid_t hamil_group = 0;
    hid_t wf_group = 0;
    hid_t kpf_group = 0;
    if(pct.worldrank == 0) {

        hdf_filename += ".h5";
        remove(hdf_filename.c_str());
        h5file = H5Fcreate(hdf_filename.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        hamil_group = makeHDFGroup("Hamiltonian", h5file);
        wf_group = makeHDFGroup("Wavefunction", h5file);
        kpf_group = makeHDFGroup("KPFactorized", hamil_group);
        write_basics(hamil_group, QKtoK2, kminus);
        write_waves_afqmc(wf_group);
    }
    int Ncho_max = ct.exxchol_max * ct.qmc_nband * nkpts;
    int ij_tot = ct.qmc_nband * ct.qmc_nband;
    size_t alloc1 = nkpts * Ncho_max * ij_tot * sizeof(std::complex<double>);
    size_t alloc2 = nkpts * ij_tot * coarse_pwaves->pbasis * sizeof(std::complex<double>);
    rmg::printlog("\n Memory usage (Mbytes) in Vexx_integrals");
    rmg::printlog("\n          CholVec:   %8.2f ", (double)alloc1/1000.0/1000.0);
    rmg::printlog("\n          Xaoik:     %8.2f ", (double)alloc2/1000.0/1000.0);
    rmg::printlog("\n          Xaolj:     %8.2f ", (double)alloc2/1000.0/1000.0);

    int pbasis = coarse_pwaves->pbasis;
    // Xaoij, Xaolj are distributed differently, it is not the 3D domain decomposiiont. just 1D even distribution.
    std::complex<double> *Cholvec = new std::complex<double>[nkpts * Ncho_max * ij_tot];
    std::complex<double> *Xaolj = new std::complex<double>[nkpts * ij_tot * pbasis];
    std::complex<double> *Xaoik = new std::complex<double>[nkpts * ij_tot * pbasis];
    std::complex<double> *phase_Gr = new std::complex<double>[125 * pbasis];

    int nx_grid = G.get_NX_GRID(1);
    int ny_grid = G.get_NY_GRID(1);
    int nz_grid = G.get_NZ_GRID(1);

    for(int i = -2; i <=2; i++) {
        for(int j = -2; j <=2; j++) {
            for(int k = -2; k <=2; k++) {
                int ijk = (i+2) * 5 * 5 + (j+2) * 5 + k+2;
                for(int ix = 0; ix < nx_grid; ix++) {
                    for(int iy = 0; iy < ny_grid; iy++) {
                        for(int iz = 0; iz < nz_grid; iz++) {
                            int idx = ix * ny_grid * nz_grid + iy * nz_grid + iz;
                            idx -= my_rank * pbasis;
                            if(idx < 0 || idx >= pbasis) continue;

                            double kr = i*ix/(double)nx_grid + j * iy/(double)ny_grid + k * iz/(double)nz_grid;
                            phase_Gr[ijk*pbasis + idx] = std::exp( std::complex<double>(0.0, kr * twoPI));
                        }
                    }
                }
            }
        }
    }
    double *residual = new double[nkpts * ij_tot]();

    std::complex<double> *Exxinte = new std::complex<double>[ij_tot * ij_tot]();
    std::vector<int> Ncho;
    Ncho.resize(nkpts, 0);
    for(int iq = 0; iq < nkpts; iq++){
        //if(iq > kminus[iq]) continue;

        for(int k1 = 0; k1 < nkpts; k1++){
            int k2 = QKtoK2[iq][k1];
            waves_pair_and_fft(k1, k2, &Xaolj[k1 * ij_tot * pbasis], &Xaoik[k1 * ij_tot * pbasis]);
            for(int ij = 0; ij < ij_tot; ij++){
                residual[k1 * ij_tot + ij] = 0.0;
                for(int idx = 0; idx< pbasis; idx++){
                    residual[k1 * ij_tot + ij] += std::real(Xaoik[(k1*ij_tot + ij)*pbasis + idx] 
                            * std::conj(Xaolj[(k1 * ij_tot + ij)*pbasis + idx]));
                }
            }

        }

        int count = nkpts * ij_tot;
        MPI_Allreduce(MPI_IN_PLACE, residual, count, MPI_DOUBLE, MPI_SUM, G.comm);

        if(my_rank == 0 && ct.verbose) 
            for(int ij = 0; ij < ij_tot; ij++) printf("\n iq: %d  ij: %d <ij|ij> = %f ", iq, ij, residual[ij]);

        Ncho[iq] = Vexx_int_oneQ(iq, QKtoK2, Cholvec, phase_Gr, Xaoik, Xaolj, residual, ij_tot, Ncho_max, pbasis, G.comm);
        if(my_rank == 0 && ct.verbose) 
        {
            boost::multi_array_ref<std::complex<double>, 3> Cholvec_3d{Cholvec, boost::extents[nkpts][ij_tot][Ncho_max]};
            for (int i = 0; i < ct.qmc_nband; i++)
                for (int j = 0; j < ct.qmc_nband; j++)
                    for (int k = 0; k < ct.qmc_nband; k++)
                        for (int l = 0; l < ct.qmc_nband; l++)
                        {
                            int ij = i * ct.qmc_nband + j;
                            int kl = l * ct.qmc_nband + k;
                            std::complex<double> tem = 0.0;
                            for(int iv = 0; iv < Ncho[iq]; iv++) tem += Cholvec_3d[0][ij][iv] * std::conj(Cholvec_3d[0][kl][iv]); 

                            //    psi_i(r1) psi_j(r2) 1/|r1-r2| conj(psi_k(r1)) conj(psi_l(r2))
                            printf("\n K_ijkl %d %d %d %d  %f %f", i, j, k, l, std::real(tem), std::imag(tem));
                        }
        }

        if(pct.worldrank == 0) {
            hsize_t h_dims[4];
            h_dims[0] = nkpts;
            h_dims[1] = ij_tot * Ncho[iq];
            h_dims[2] = 2;
            std::string kpfac = "L"+std::to_string(iq);
            std::vector<double> temp_data;
            boost::multi_array_ref<std::complex<double>, 3> Cholvec_3d{Cholvec, boost::extents[nkpts][ij_tot][Ncho_max]};
            for(int ik = 0; ik < nkpts; ik++) {
                for(int ij = 0; ij < ij_tot; ij++) {
                    for(int iv = 0; iv < Ncho[iq]; iv++) {
                        temp_data.push_back(std::real(Cholvec_3d[ik][ij][iv]));
                        temp_data.push_back(std::imag(Cholvec_3d[ik][ij][iv]));
                    }
                }
            }
            writeNumsToHDF(kpfac, temp_data, kpf_group, 3, h_dims);

        }

    }

    fflush(NULL);
    if(pct.worldrank == 0) {
        writeNumsToHDF("NCholPerKP", Ncho, hamil_group);
        std::vector<double> hcore;
        hcore.resize(ct.qmc_nband * ct.qmc_nband * 2);
        hsize_t h_dims[3];
        h_dims[0] = ct.qmc_nband;
        h_dims[1] = ct.qmc_nband;
        h_dims[2] = 2;
        for(int ik = 0; ik < ct.klist.num_k_all; ik++)
        {   
            for(int idx = 0; idx < ct.qmc_nband * ct.qmc_nband; idx++) {
                hcore[2*idx + 0] = std::real(Hcore[ik * ct.qmc_nband * ct.qmc_nband + idx]);
                hcore[2*idx + 1] = std::imag(Hcore[ik * ct.qmc_nband * ct.qmc_nband + idx]);
            }

            std::string hkp = "H1_kp" + std::to_string(ik);
            writeNumsToHDF(hkp, hcore, hamil_group, 3, h_dims);
        }

        for(int ik = 0; ik < ct.klist.num_k_all; ik++)
        {   
            for(int idx = 0; idx < ct.qmc_nband * ct.qmc_nband; idx++) {
                hcore[2*idx + 0] = std::real(Hcore_kin[ik * ct.qmc_nband * ct.qmc_nband + idx]);
                hcore[2*idx + 1] = std::imag(Hcore_kin[ik * ct.qmc_nband * ct.qmc_nband + idx]);
            }

            std::string hkp = "H1_kin_kp" + std::to_string(ik);
            writeNumsToHDF(hkp, hcore, hamil_group, 3, h_dims);
        }
        H5Fclose(h5file);
    }
    fflush(NULL);
    delete [] Cholvec;
    delete [] Xaolj;
    delete [] Xaoik;
    delete [] phase_Gr;
    delete [] residual;
    delete [] Exxinte;

    fflush(NULL);
    //printf("\n  ababad \n");
    fflush(NULL);


}
template int Exxbase<double>::Vexx_int_oneQ(int iq, int_2d_array QKtoK2, std::complex<double> *Cholvec, 
        std::complex<double> *phase_Gr, std::complex<double> *Xaoik, std::complex<double> *Xaolj,
        double *residual, int ij_tot, int Ncho_max, int pbasis, MPI_Comm comm);
template int Exxbase<std::complex<double>>::Vexx_int_oneQ(int iq, int_2d_array QKtoK2, std::complex<double> *Cholvec, 
        std::complex<double> *phase_Gr, std::complex<double> *Xaoik, std::complex<double> *Xaolj,
        double *residual, int ij_tot, int Ncho_max, int pbasis, MPI_Comm comm);

template <class T> int Exxbase<T>::Vexx_int_oneQ(int iq, int_2d_array QKtoK2, std::complex<double> *Cholvec, 
        std::complex<double> *phase_Gr, std::complex<double> *Xaoik, std::complex<double> *Xaolj,
        double *residual, int ij_tot, int Ncho_max, int pbasis, MPI_Comm comm)
{
    double tol= 1.0e-5;
    int nkpts = ct.klist.num_k_all;
    for(int i = 0; i < nkpts * ij_tot * Ncho_max; i++) Cholvec[i] = 0.0;
    int k1max, k2max, ij_max;
    double maxv = 0.0;
    int_2d_array done;
    done.resize(boost::extents[nkpts][ij_tot]);
    std::fill(done.data(), done.data() + done.num_elements(), 0);

    std::complex<double> *NewCholvec = new std::complex<double>[nkpts * ij_tot];
    boost::multi_array_ref<std::complex<double>, 2> NewCholvec_2d{NewCholvec, boost::extents[nkpts][ij_tot]};
    boost::multi_array_ref<std::complex<double>, 3> Cholvec_3d{Cholvec, boost::extents[nkpts][ij_tot][Ncho_max]};
    std::complex<double> *Vbuff = new std::complex<double> [pbasis];
    std::complex<double> *Xkl_0 = new std::complex<double> [pbasis];


    double kq[3];
    int iv;
    for(iv = 0; iv < Ncho_max; iv++) {
        maxv = 0.0;
        k1max = -1;
        ij_max = -1;
        for(int k1 = 0; k1 < nkpts; k1++) {
            for(int ij = 0; ij < ij_tot; ij++) {
                if( std::abs(residual[k1 * ij_tot + ij]) > maxv) {
                    k1max = k1;
                    ij_max = ij;
                    maxv = std::abs(residual[k1 * ij_tot + ij]);
                }
            }
        }

        if(ct.verbose)rmg::printlog("\n residual for Chol: iq %d iv %d maxv %e at k1max %d ij_max %d", iq, iv, maxv, k1max, ij_max);
        if(maxv < tol) break;

        if(done[k1max][ij_max]) {
            throw RmgFatalException() << "error in Cholesky k1max= " << k1max << " ij_max " << ij_max << "\n";
        }
        done[k1max][ij_max] = 1;        
        k2max = QKtoK2[iq][k1max];
        for(int idx = 0; idx < pbasis; idx++) Xkl_0[idx] = Xaolj[k1max * ij_tot * pbasis + ij_max * pbasis + idx];
        for(int ivb = 0; ivb < iv; ivb++) Vbuff[ivb] = Cholvec[ivb * nkpts * ij_tot + k1max * ij_tot + ij_max];
        for(int ivb = 0; ivb < iv; ivb++) Vbuff[ivb] = Cholvec_3d[k1max][ij_max][ivb];

        for(int k1 = 0; k1 < nkpts; k1++) {
            int k2 = QKtoK2[iq][k1];
            kq[0] = ct.klist.k_all_xtal[k2][0] - ct.klist.k_all_xtal[k1][0] 
                + ct.klist.k_all_xtal[k1max][0] - ct.klist.k_all_xtal[k2max][0];
            kq[1] = ct.klist.k_all_xtal[k2][1] - ct.klist.k_all_xtal[k1][1] 
                + ct.klist.k_all_xtal[k1max][1] - ct.klist.k_all_xtal[k2max][1];
            kq[2] = ct.klist.k_all_xtal[k2][2] - ct.klist.k_all_xtal[k1][2] 
                + ct.klist.k_all_xtal[k1max][2] - ct.klist.k_all_xtal[k2max][2];
            //  kq should be -1, 0, or 1, 
            int g_x = (int)( kq[0] + 2.01);
            int g_y = (int)( kq[1] + 2.01);
            int g_z = (int)( kq[2] + 2.01);

            if(g_x < 0 || g_x > 4 ||g_y < 0 || g_y > 4 ||g_z < 0 || g_z > 4 ) {
                throw RmgFatalException() << "error in Q and k2-k1: g_x=" 
                    <<  g_x << " gy=" << g_y <<" gz=" << g_z << "\n";
            }

            // phjase index of the G
            int g_xyz = g_x * 25 + g_y * 5 + g_z;

            for(int ij = 0;  ij < ij_tot; ij++) {
                NewCholvec_2d[k1][ij] = 0.0;
                for(int idx = 0; idx < pbasis; idx++){
                    NewCholvec_2d[k1][ij] += Xaoik[k1*ij_tot*pbasis + ij * pbasis + idx] * std::conj(Xkl_0[idx] * phase_Gr[g_xyz * pbasis +idx]);
                }
            }

        }

        int count = nkpts * ij_tot;
        MPI_Allreduce(MPI_IN_PLACE, NewCholvec, count, MPI_DOUBLE_COMPLEX, MPI_SUM, comm);

        for(int k1 = 0; k1 < nkpts; k1++){
            for(int ij = 0; ij < ij_tot; ij++){
                Cholvec_3d[k1][ij][iv] = NewCholvec_2d[k1][ij];
                for(int iv_pre = 0; iv_pre < iv; iv_pre++) {
                    Cholvec_3d[k1][ij][iv] -= Cholvec_3d[k1][ij][iv_pre] * std::conj(Vbuff[iv_pre]);
                }
                Cholvec_3d[k1][ij][iv] /= std::sqrt(maxv);

                residual[k1*ij_tot+ij] -= std::real(Cholvec_3d[k1][ij][iv] * std::conj(Cholvec_3d[k1][ij][iv]) );
            }
        }

    }
    rmg::printlog("\n residual for Chol: iq %d num_chovec %d maxv %e", iq, iv, maxv);
    delete [] Vbuff;
    delete [] Xkl_0;
    return iv;
}

template void Exxbase<double>::waves_pair_and_fft(int k1, int k2, std::complex<double> *Xaolj_one, 
        std::complex<double> *Xaoik_one);
template void Exxbase<std::complex<double>>::waves_pair_and_fft(int k1, int k2, std::complex<double> *Xaolj_one, 
        std::complex<double> *Xaoik_one);
template <class T> void Exxbase<T>::waves_pair_and_fft(int k1, int k2, std::complex<double> *Xaolj_one, 
        std::complex<double> *Xaoik_one)
{
    // read and rotate the wavefybctions
    int nx_grid = G.get_NX_GRID(1);
    int ny_grid = G.get_NY_GRID(1);
    int nz_grid = G.get_NZ_GRID(1);

    alpha = L.get_omega() / ((double)(G.get_NX_GRID(1) * G.get_NY_GRID(1) * G.get_NZ_GRID(1)));
    int ngrid = nx_grid * ny_grid * nz_grid;

    int pbasis = G.get_P0_BASIS(1);

    size_t length = (size_t)ct.qmc_nband * ngrid * sizeof(T);
    //printf("\n Memory(MB) for psi_k1, psi_k2: %f", double(length)/1000.0/1000.0 );

    T *psi_k1 = (T *)RmgMallocHost(length);
    T *psi_k2 = (T *)RmgMallocHost(length);
    T *psi_k1_map;
    T *psi_k2_map;

    int k1_irr = ct.klist.k_map_index[k1];
    int isym_k1 = ct.klist.k_map_symm[k1];
    int isyma_k1 = std::abs(isym_k1) -1;
    int k2_irr = ct.klist.k_map_index[k2];
    int isym_k2 = ct.klist.k_map_symm[k2];
    int isyma_k2 = std::abs(isym_k2) -1;
    double kq[3];

    kq[0] = ct.klist.k_all_xtal[k1][0] - ct.klist.k_all_xtal[k2][0];
    kq[1] = ct.klist.k_all_xtal[k1][1] - ct.klist.k_all_xtal[k2][1];
    kq[2] = ct.klist.k_all_xtal[k1][2] - ct.klist.k_all_xtal[k2][2];
    double v0, v1, v2;

    v0 = kq[0] *Rmg_L.b0[0] + kq[1] *Rmg_L.b1[0] + kq[2] *Rmg_L.b2[0];
    v1 = kq[0] *Rmg_L.b0[1] + kq[1] *Rmg_L.b1[1] + kq[2] *Rmg_L.b2[1];
    v2 = kq[0] *Rmg_L.b0[2] + kq[1] *Rmg_L.b1[2] + kq[2] *Rmg_L.b2[2];

    kq[0] = v0 * twoPI;
    kq[1] = v1 * twoPI;
    kq[2] = v2 * twoPI;


    setup_gfac(kq);

    std::string filename_k1 = wavefile + "_spin"+std::to_string(pct.spinpe) + "_kpt" + std::to_string(k1_irr);
    RmgTimer *RT1 = new RmgTimer("5-Functional: mmap");
    int serial_fd_k1 = open(filename_k1.c_str(), O_RDONLY, (mode_t)0600);
    if(serial_fd_k1 < 0)
        throw RmgFatalException() << "Error! Could not open " << filename_k1 << " . Terminating.\n";

    psi_k1_map = (T *)mmap(NULL, length, PROT_READ, MAP_PRIVATE, serial_fd_k1, 0);

    std::string filename_k2 = wavefile + "_spin"+std::to_string(pct.spinpe) + "_kpt" + std::to_string(k2_irr);
    int serial_fd_k2 = open(filename_k2.c_str(), O_RDONLY, (mode_t)0600);
    if(serial_fd_k2 < 0)
        throw RmgFatalException() << "Error! Could not open " << filename_k2 << " . Terminating.\n";

    psi_k2_map = (T *)mmap(NULL, length, PROT_READ, MAP_PRIVATE, serial_fd_k2, 0);

    MPI_Barrier(G.comm);
    delete RT1;


    // rotate wavefunctions for q point from symmetry-related k point.
    // define exp(-i (k-q) r) 
    int ixx, iyy, izz;
    for (int ix = 0; ix < nx_grid; ix++) {
        for (int iy = 0; iy < ny_grid; iy++) {
            for (int iz = 0; iz < nz_grid; iz++) {

                symm_ijk(&Rmg_Symm->sym_rotate[isyma_k1 *9], &Rmg_Symm->ftau_wave[isyma_k1*3], ix, iy, iz, ixx, iyy, izz, nx_grid, ny_grid, nz_grid);

                if(isym_k1 >= 0)
                {
                    for(int st = 0; st < ct.qmc_nband; st++)
                    {
                        psi_k1[st * ngrid + ix * ny_grid * nz_grid + iy * nz_grid + iz]
                            = (psi_k1_map[st * ngrid + ixx * ny_grid * nz_grid + iyy * nz_grid + izz]);
                    }
                }
                else
                {
                    for(int st = 0; st < ct.qmc_nband; st++)
                    {
                        psi_k1[st * ngrid + ix * ny_grid * nz_grid + iy * nz_grid + iz]
                            = MyConj(psi_k1_map[st * ngrid + ixx * ny_grid * nz_grid + iyy * nz_grid + izz]);
                    }
                }

                symm_ijk(&Rmg_Symm->sym_rotate[isyma_k2 *9], &Rmg_Symm->ftau_wave[isyma_k2*3], ix, iy, iz, ixx, iyy, izz, nx_grid, ny_grid, nz_grid);

                if(isym_k2 >= 0)
                {
                    for(int st = 0; st < ct.qmc_nband; st++)
                    {
                        psi_k2[st * ngrid + ix * ny_grid * nz_grid + iy * nz_grid + iz]
                            = (psi_k2_map[st * ngrid + ixx * ny_grid * nz_grid + iyy * nz_grid + izz]);
                    }
                }
                else
                {
                    for(int st = 0; st < ct.qmc_nband; st++)
                    {
                        psi_k2[st * ngrid + ix * ny_grid * nz_grid + iy * nz_grid + iz]
                            = MyConj(psi_k2_map[st * ngrid + ixx * ny_grid * nz_grid + iyy * nz_grid + izz]);
                    }
                }


            }
        }

    }

    int my_rank = G.get_rank();
    int npes = G.get_NPES();
    if(npes * pbasis != ngrid) {
        printf("\n npes = %d pbasis = %d ngrid = %d\n", npes, pbasis, ngrid);
        fflush(NULL);
        throw RmgFatalException() << "Error! npes * pbasis != ngrids \n ";
    }
    for(int st_k1 = 0; st_k1 < ct.qmc_nband; st_k1++){
        for(int st_k2 = 0; st_k2 < ct.qmc_nband; st_k2++){
            for(int idx = 0; idx < pbasis; idx++) {
                int idx_g = my_rank * pbasis + idx;
                Xaolj_one[(st_k1 * ct.qmc_nband + st_k2 ) *pbasis + idx] 
                    = psi_k1[st_k1 * ngrid + idx_g] * std::conj(psi_k2[st_k2 * ngrid + idx_g]);
            }
        }
    }

    int state_per_pe = (ct.qmc_nband + npes -1)/npes;

    length = ngrid * sizeof(std::complex<double>);
    std::complex<double> *xij_fft = (std::complex<double> *)RmgMallocHost(length);

    alpha = L.get_omega() / ((double)(G.get_NX_GRID(1) * G.get_NY_GRID(1) * G.get_NZ_GRID(1)));
    // normalized number of kpoint as in QE-QMCPACK interface. It will be consistent with afqmc
    double scale = 1.0 / (double)(pwave->global_basis * ct.klist.num_k_all);
    scale = scale * alpha;
    for(int st_k1 = 0; st_k1 < ct.qmc_nband; st_k1++){
        for(int ips = 0; ips < state_per_pe; ips++) {
            {
                int st_k2 = ips * npes + my_rank;
                for(int idx = 0; idx < ngrid; idx++) xij_fft[idx] = 0.0;
                if(st_k2 < ct.qmc_nband) {
                    fftpair(&psi_k1[st_k1 * ngrid], &psi_k2[st_k2 * ngrid], xij_fft, gfac);
                }
            }
            MPI_Barrier(G.comm); 
            for(int ip = 0; ip < npes; ip++) {
                if( ips * npes + ip >= ct.qmc_nband) break;
                int st_k2 = ips * npes + ip;

                std::complex<double> *rbuf = &Xaoik_one[(st_k1 * ct.qmc_nband + st_k2 ) *pbasis];
                MPI_Scatter(xij_fft, pbasis, MPI_DOUBLE_COMPLEX, rbuf, pbasis, MPI_DOUBLE_COMPLEX, ip, G.comm); 
                for(int idx = 0; idx < pbasis; idx++) rbuf[idx] *= scale;
            }
        }
    }

    RmgFreeHost(xij_fft);
    RmgFreeHost(psi_k1);
    RmgFreeHost(psi_k2);
    munmap(psi_k1_map, length);
    munmap(psi_k2_map, length);
    close(serial_fd_k1);
    close(serial_fd_k2);
}

template <class T> Exxbase<T>::~Exxbase(void)
{

    if(mode == EXX_DIST_FFT) return;

#if SYCL_ENABLED
    free_sycl_fft();
#endif
    RmgFreeHost(gfac);
#if CUDA_ENABLED || HIP_ENABLED || SYCL_ENABLED
    gpuFree(gfac_dev);
    gpuFree(gfac_dev_packed);
#endif
    delete LG;
    MPI_Comm_free(&lcomm); 
    delete pwave;
}

template void Exxbase<double>::ReadWfsFromSingleFile();
template void Exxbase<std::complex<double>>::ReadWfsFromSingleFile();
template <class T> void Exxbase<T>::ReadWfsFromSingleFile()
{
    RmgTimer RTF("5-Functional");   // exchange counts in the Functional total
    // Write the domain distributed wavefunction array and map it to psi_s
    MPI_Datatype wftype = MPI_DOUBLE;
    if(typeid(T) == typeid(std::complex<double>)) wftype = MPI_DOUBLE_COMPLEX;

    int sizes_c[3];
    int subsizes_c[3];
    int starts_c[3];

    sizes_c[0] = G.get_NX_GRID(1);
    sizes_c[1] = G.get_NY_GRID(1);
    sizes_c[2] = G.get_NZ_GRID(1);

    subsizes_c[0] = G.get_PX0_GRID(1);
    subsizes_c[1] = G.get_PY0_GRID(1);
    subsizes_c[2] = G.get_PZ0_GRID(1);

    starts_c[0] = G.get_PX_OFFSET(1);
    starts_c[1] = G.get_PY_OFFSET(1);
    starts_c[2] = G.get_PZ_OFFSET(1);

    int order = MPI_ORDER_C;
    MPI_Info fileinfo;
    MPI_Datatype grid_c;
    MPI_Status status;

    MPI_Type_create_subarray(3, sizes_c, subsizes_c, starts_c, order, wftype, &grid_c);
    MPI_Type_commit(&grid_c);

    MPI_Info_create(&fileinfo);

    int amode = MPI_MODE_RDONLY;
    MPI_File mpi_fhand ;

    MPI_Barrier(G.comm);

    for(int ik = 0; ik < ct.num_kpts_pe; ik++)
    {
        int ik_glob = ik + pct.kstart;
        std::string filename = wavefile + "_spin"+std::to_string(pct.spinpe) + "_kpt" + std::to_string(ik_glob);
        int flag = MPI_File_open(G.comm, filename.c_str(), amode, fileinfo, &mpi_fhand);
        if(flag) 
            throw RmgFatalException() << "Error! Could not open " << filename << " . Terminating.\n";
        MPI_Offset disp = 0;

        T *wfptr;
        MPI_File_set_view(mpi_fhand, disp, wftype, grid_c, "native", MPI_INFO_NULL);
        int dis_dim = G.get_P0_BASIS(1);
        for(int st=0;st < nstates;st++)
        {
            wfptr = &psi[ik * ct.max_states * dis_dim + st * dis_dim];
            MPI_File_read_all(mpi_fhand, wfptr, dis_dim, wftype, &status);
        }
        MPI_Barrier(G.comm);
        MPI_File_close(&mpi_fhand);
    }
    MPI_Barrier(G.comm);
    MPI_Type_free(&grid_c);
    fflush(NULL);
    MPI_Barrier(G.comm);
}

template void Exxbase<double>::WriteWfsToSingleFile();
template void Exxbase<std::complex<double>>::WriteWfsToSingleFile();
template <class T> void Exxbase<T>::WriteWfsToSingleFile()
{
    RmgTimer RTF("5-Functional");   // exchange counts in the Functional total
    // Write the domain distributed wavefunction array and map it to psi_s
    MPI_Datatype wftype = MPI_DOUBLE;
    if(typeid(T) == typeid(std::complex<double>)) wftype = MPI_DOUBLE_COMPLEX;

    int sizes_c[4];
    int subsizes_c[4];
    int starts_c[4];

    sizes_c[0] = nstates;
    sizes_c[1] = G.get_NX_GRID(1);
    sizes_c[2] = G.get_NY_GRID(1);
    sizes_c[3] = G.get_NZ_GRID(1);

    subsizes_c[0] = nstates;
    subsizes_c[1] = G.get_PX0_GRID(1);
    subsizes_c[2] = G.get_PY0_GRID(1);
    subsizes_c[3] = G.get_PZ0_GRID(1);

    starts_c[0] = 0;
    starts_c[1] = G.get_PX_OFFSET(1);
    starts_c[2] = G.get_PY_OFFSET(1);
    starts_c[3] = G.get_PZ_OFFSET(1);

    int order = MPI_ORDER_C;
    MPI_Info fileinfo;
    MPI_Datatype grid_c;
    MPI_Status status;

    MPI_Type_create_subarray(4, sizes_c, subsizes_c, starts_c, order, wftype, &grid_c);
    MPI_Type_commit(&grid_c);

    MPI_Info_create(&fileinfo);

    int amode = MPI_MODE_RDWR|MPI_MODE_CREATE;
    MPI_File mpi_fhand ;

    MPI_Barrier(G.comm);

    for(int ik = 0; ik < ct.num_kpts_pe; ik++)
    {
        int ik_glob = ik + pct.kstart;
        std::string filename = wavefile + "_spin"+std::to_string(pct.spinpe) + "_kpt" + std::to_string(ik_glob);
        MPI_File_open(G.comm, filename.c_str(), amode, fileinfo, &mpi_fhand);
        MPI_Offset disp = 0;

        T *wfptr;
        MPI_File_set_view(mpi_fhand, disp, wftype, grid_c, "native", MPI_INFO_NULL);
        int dis_dim = G.get_P0_BASIS(1);

        wfptr = &psi[(ik * ct.max_states * dis_dim) * ct.noncoll_factor];
        // Stores a copy of the wavefunctions in upper half of orbital storage and
        // filters the lower half by factor so they can be written to disk then
        // original are copied back at the end of the loop
        filter_wfgrid(wfptr, ct.exx_filter_fraction);

        dis_dim = dis_dim * nstates;
        MPI_File_write_all(mpi_fhand, wfptr, dis_dim, wftype, &status);
        if(ct.noncoll) {
            wfptr += dis_dim;
            MPI_File_write_all(mpi_fhand, wfptr, dis_dim, wftype, &status);
        }

        MPI_Barrier(G.comm);
        MPI_File_close(&mpi_fhand);
        // Copy original orbitals back
        if(ct.exx_filter_fraction < 1.0)
        {
            // filter_wfgrid kept the originals just above this k-point's orbitals (wfptr + nstates states),
            // not above the first k-point's.
            T *kptr0 = &psi[(ik * ct.max_states * G.get_P0_BASIS(1)) * ct.noncoll_factor];
            std::memcpy(kptr0, 
                    &kptr0[(size_t)nstates * (size_t)ct.noncoll_factor * (size_t)G.get_P0_BASIS(1)],
                    (size_t)nstates * (size_t)G.get_P0_BASIS(1)*sizeof(T)*(size_t)ct.noncoll_factor);
        }

    }
    MPI_Type_free(&grid_c);
    fflush(NULL);
    MPI_Barrier(G.comm);
    // Vexx reads the files of every k-point, so all kpoint groups must have finished writing.
    MPI_Barrier(pct.kpsub_comm);
}


template <> void Exxbase<std::complex<double>>::Vexx(std::complex<double> *vexx, bool use_float_fft)
{
    RmgTimer RTF("5-Functional");   // exchange counts in the Functional total
    // Slot vectors of the previous operator for the current orbitals (prev_vexx, mixing, vexx_RMS).
    AceExpand(vexx);
    RmgTimer RT0("5-Functional: Exx potential");
    double scale = - 1.0 / (double)pwave->global_basis;

    if(mode == EXX_DIST_FFT)
        throw RmgFatalException() << "EXX_DIST_FFT mode is only for Gamma point  \n";

    // Highest state occupied at any k-point. occ_k holds spin occupations in [0,1] for a
    // spin polarized run and [0,2] otherwise; occ_norm scales them to [0,1].
    double occ_norm = (ct.nspin == 1) ? 0.5 : 1.0;
    // Spinor components per orbital (2 with spin-orbit / noncollinear spin). An orbital is stored as
    // its spin up component followed by its spin down component, in memory (pbasis points each) and
    // in the wavefunction file (the full grid each). The pair density sums over the components and
    // the exchange potential of each component is built from the same component of psi_j.
    const int ncomp = ct.noncoll_factor;
    int nstates_occ = 0;
    for(int kpt=0;kpt < ct.num_kpts;kpt++)
        for(int st=0;st < nstates;st++)
            if(std::abs(occ_k[(size_t)kpt*nstates + st]) > 1.0e-8) nstates_occ = std::max(nstates_occ, st+1);
    MPI_Allreduce(MPI_IN_PLACE, &nstates_occ, 1, MPI_INT, MPI_MAX, G.comm);

    std::vector<std::complex<double> *> pvec;
    std::vector<std::complex<float> *> wvec;
    pvec.resize(ct.OMP_THREADS_PER_NODE);
    wvec.resize(ct.OMP_THREADS_PER_NODE);
    for(int tid=0;tid < ct.OMP_THREADS_PER_NODE;tid++)
    {
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
        gpuMallocHost((void **)&pvec[tid], sizeof(std::complex<double>) * pwave->pbasis);
        gpuMallocHost((void **)&wvec[tid], sizeof(std::complex<float>) * pwave->pbasis);
#else
        pvec[tid] = (std::complex<double> *)fftw_malloc(sizeof(std::complex<double>) * pwave->pbasis);
        wvec[tid] = (std::complex<float> *)fftw_malloc(sizeof(std::complex<float>) * pwave->pbasis);
#endif
    }

    // The serial wavefunction files are written below, after the GPU setup, unless the orbitals are
    // transposed in memory instead.
    RmgTimer *RT1 = nullptr;

    // Loop over blocks and process fft pairs I am responsible for
    int my_rank = G.get_rank();
    int npes = G.get_NPES();

    size_t length = (size_t)nstates * (size_t)ncomp * (size_t)pwave->pbasis * sizeof(std::complex<double>);
    std::complex<double> *psi_q = (std::complex<double> *)RmgMallocHost(length);
    // One state of the q-point file, read with pread and then rotated into psi_q.
    std::complex<double> *qraw = new std::complex<double>[(size_t)ncomp * pwave->pbasis];
    double kq[3];

    // Send and receive buffers of the row exchange, two of each so a round's MPI_Ialltoallv overlaps the
    // next round's rows. A send buffer holds one full row remapped into per-rank blocks; a receive buffer
    // holds this rank's block of each of the npes rows of a round.
    std::complex<double> *sbuf[2], *rbuf[2];
    for(int b = 0;b < 2;b++)
    {
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
        gpuMallocHost((void **)&sbuf[b], 2*(size_t)ncomp*(size_t)pwave->pbasis*sizeof(double));
        gpuMallocHost((void **)&rbuf[b], 2*(size_t)ncomp*(size_t)npes*(size_t)pbasis*sizeof(double));
#else
        MPI_Alloc_mem(2*(size_t)ncomp*pwave->pbasis*sizeof(double), MPI_INFO_NULL, &sbuf[b]);
        MPI_Alloc_mem(2*(size_t)ncomp*(size_t)npes*(size_t)pbasis*sizeof(double), MPI_INFO_NULL, &rbuf[b]);
#endif
    }
    std::vector<int> rcounts(npes, ncomp * pbasis), rdispls(npes);
    for(int s = 0;s < npes;s++) rdispls[s] = s * ncomp * pbasis;
    // Send side of the row exchange: every rank gets all components of its subdomain.
    std::vector<int> scounts(npes), sdispls(npes);
    for(int s = 0;s < npes;s++)
    {
        scounts[s] = ncomp * recvcounts[s];
        sdispls[s] = ncomp * irecvoffsets[s];
    }

    std::complex<double> *vexx_global = new std::complex<double>[(size_t)ncomp * pwave->pbasis]();
    bool kgpu_overlap = false;   // RMG_EXX_GPU_OVERLAP with the GPU rows (ExxGpuKpoint::Overlap)
    bool kgpu_dist = false;      // distributed q blocks (see below)

    // Full-grid states of a k-point file, gathered so every rank has all of them: rank r holds states
    // dsp[r] .. dsp[r]+cnt[r]-1 of buf on entry. A single Allgatherv of all occupied states can be very
    // large (~450 MB for 128 spin-unpolarised states on a 48x48x96 grid), and large collectives can hang
    // on Frontier well below the 32 bit limits (the reason for rmg::block_allreduce), so the gather runs
    // in rounds of at most share_blk states per rank. RMG_EXX_SHARE_STATES sets share_blk (default 1);
    // 0 restores the single call.
    const size_t nbasis_full = (size_t)G.get_NX_GRID(1) * (size_t)G.get_NY_GRID(1) * (size_t)G.get_NZ_GRID(1);
    auto gather_states = [&](std::complex<double> *buf, std::vector<int> &cnt, std::vector<int> &dsp, int blk) {
        static int share_blk = -1;
        if(share_blk < 0)
        {
            const char *e = std::getenv("RMG_EXX_SHARE_STATES");
            share_blk = e ? std::max(0, std::atoi(e)) : 1;
        }
        MPI_Datatype statetype;
        MPI_Type_contiguous((int)((size_t)ncomp * nbasis_full), MPI_DOUBLE_COMPLEX, &statetype);
        MPI_Type_commit(&statetype);
        if(share_blk == 0 || share_blk >= blk)
        {
            MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, buf, cnt.data(), dsp.data(), statetype, G.comm);
        }
        else
        {
            std::vector<int> rc(npes), rd(npes);
            for(int k0 = 0;k0 < blk;k0 += share_blk)
            {
                for(int r = 0;r < npes;r++)
                {
                    rc[r] = std::max(0, std::min(share_blk, cnt[r] - k0));
                    rd[r] = dsp[r] + std::min(k0, cnt[r]);
                }
                MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, buf, rc.data(), rd.data(), statetype, G.comm);
            }
        }
        MPI_Type_free(&statetype);
    };

    // Reads states first .. first+count-1 of an orbital file with pread (much faster than faulting the
    // pages of a mmap in from the file system) into buf, at their own positions.
    auto read_states = [&](int fd, const std::string &fname, std::complex<double> *buf, int first, int count) {
        for(int st = first; st < first + count; st++)
        {
            size_t want = (size_t)ncomp * nbasis_full * sizeof(std::complex<double>);
            off_t fofs = (off_t)st * (off_t)want;
            char *rp = (char *)&buf[(size_t)st * (size_t)ncomp * nbasis_full];
            while(want > 0)
            {
                ssize_t got = pread(fd, rp, want, fofs);
                if(got <= 0)
                    throw RmgFatalException() << "Error! Could not read " << fname << " . Terminating.\n";
                rp += got;
                fofs += got;
                want -= (size_t)got;
            }
        }
    };

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    // Rows on the GPU (ExxGpuKpoint), in one of two layouts. All ranks of the k-point group must take the
    // same one (the rows are exchanged collectively), so the memory checks are agreed over G.comm.
    //
    // Distributed q blocks (default): every rank keeps only its own block of the occupied q states (the
    // ones it reads from the file) and adds their contribution to every row of the k-point. The k-point
    // states, the same for every q, are shared once per k-point, and the partial rows are summed and
    // distributed with a reduce-scatter once per k-point; no q states are exchanged at all (they were
    // gathered onto every rank for every (k, q) pair). Needs all rows and their accumulators on the device.
    //
    // Distributed rows (RMG_EXX_KPOINT_MODE=1, or when the rows do not fit): rank s owns rows
    // i = r*npes + s, every q-point's occupied states are gathered onto every rank, and the finished rows
    // are exchanged once per k-point.
    //
    // RMG_EXX_KPOINT_GPU=0 keeps the host path.
    ExxGpuKpoint *kgpu = nullptr;
    {
        int nxg = G.get_NX_GRID(1), nyg = G.get_NY_GRID(1), nzg = G.get_NZ_GRID(1);
        int max_rows = (nstates + npes - 1) / npes;
        int qblk = (nstates_occ + npes - 1) / npes;
        static const int kmode_env = [](){ const char *e = std::getenv("RMG_EXX_KPOINT_MODE");
                                           return e ? std::atoi(e) : 2; }();
        int use = (ExxGpuKpoint::Enabled() && nstates_occ > 0) ? 1 : 0;
        int dist = (use && kmode_env != 1 &&
                    ExxGpuKpoint::Fits(nxg, nyg, nzg, ncomp, qblk, nstates, use_float_fft)) ? 1 : 0;
        if(use && !dist) use = ExxGpuKpoint::Fits(nxg, nyg, nzg, ncomp, nstates_occ, max_rows, use_float_fft) ? 1 : 0;
        MPI_Allreduce(MPI_IN_PLACE, &use, 1, MPI_INT, MPI_MIN, G.comm);
        MPI_Allreduce(MPI_IN_PLACE, &dist, 1, MPI_INT, MPI_MIN, G.comm);
        if(use && !dist)
        {
            // Some rank could not hold every row: everybody uses distributed rows, if those fit everywhere.
            use = ExxGpuKpoint::Fits(nxg, nyg, nzg, ncomp, nstates_occ, max_rows, use_float_fft) ? 1 : 0;
            MPI_Allreduce(MPI_IN_PLACE, &use, 1, MPI_INT, MPI_MIN, G.comm);
        }
        if(use)
        {
            int ok = 1;
            try
            {
                if(dist)
                    kgpu = new ExxGpuKpoint(nxg, nyg, nzg, ncomp, qblk, nstates, use_float_fft, ExxGpuKpoint::DefaultMaxBatch());
                else
                    kgpu = new ExxGpuKpoint(nxg, nyg, nzg, ncomp, nstates_occ, max_rows, use_float_fft, ExxGpuKpoint::DefaultMaxBatch());
            }
            catch(const std::exception &e)
            {
                rmg::printlog("ExxGpuKpoint not used: %s\n", e.what());
                kgpu = nullptr;
                ok = 0;
            }
            MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, G.comm);
            if(!ok && kgpu) { delete kgpu; kgpu = nullptr; }
            if(kgpu) kgpu_overlap = ExxGpuKpoint::Overlap();
            if(kgpu) kgpu_dist = (dist != 0);
        }
        static bool reported = false;
        if(!reported && pct.gridpe == 0)
        {
            if(kgpu) rmg::printlog("Exact exchange k-point rows on the GPU, %s, batch %d, %s FFT plans%s\n",
                                   kgpu_dist ? "distributed q blocks" : "distributed rows", kgpu->BatchSize(),
                                   kgpu->BatchedFft() ? "batched" : "single-transform", kgpu_overlap ? ", overlapped" : "");
            else     rmg::printlog("Exact exchange k-point rows on the host\n");
            reported = true;
        }
    }
#endif

    // Distributed q blocks: all states of the current k-point (host, pinned), and the send buffer of the
    // row reduce-scatter (rs_rows full rows remapped by destination; RMG_EXX_RS_ROWS, default npes).
    std::complex<double> *krows = nullptr, *rs_send = nullptr;
    int rs_rows = npes;
    if(kgpu_dist)
    {
        const char *e = std::getenv("RMG_EXX_RS_ROWS");
        if(e && std::atoi(e) > 0) rs_rows = std::min(std::atoi(e), npes);
        krows = (std::complex<double> *)RmgMallocHost((size_t)nstates * (size_t)ncomp * nbasis_full * sizeof(std::complex<double>));
        rs_send = new std::complex<double>[(size_t)rs_rows * (size_t)ncomp * nbasis_full];
    }

    // Orbitals in memory instead of the serial files. Distributed q blocks need, for every k-point, this
    // rank's block of all its states (to gather the rows) and its block of the occupied states (its q
    // block, rotated for every q that maps onto the k-point). When this k-point group holds every
    // irreducible k-point (one k-point group), both come from the domain-decomposed orbitals with one
    // transpose each (StatesToFull, a few tens of MB per rank) instead of writing every orbital to a file
    // with MPI_File_write_all and reading blocks back. Each spinor component of a state is a separate
    // piece of the transpose, which gives the file's layout (a state's components one after the other).
    // The orbitals are filtered for the transposes exactly as for the files. RMG_EXX_INMEM=0 keeps the
    // files; RMG_EXX_INMEM_MAX_GB (default 4) bounds the memory per rank. Decided collectively over the
    // k-point group and across groups, since the file writer synchronises all groups.
    bool inmem = false;
    const int kblk_m = (nstates + npes - 1) / npes;
    const int qblk_m = (nstates_occ + npes - 1) / npes;
    std::vector<int> kcnt_m(npes), kdsp_m(npes), qcnt_m(npes), qdsp_m(npes);
    for(int r = 0;r < npes;r++)
    {
        kdsp_m[r] = std::min(r * kblk_m, nstates);
        kcnt_m[r] = std::min((r + 1) * kblk_m, nstates) - kdsp_m[r];
        qdsp_m[r] = std::min(r * qblk_m, nstates_occ);
        qcnt_m[r] = std::min((r + 1) * qblk_m, nstates_occ) - qdsp_m[r];
    }
    const size_t orb_full = (size_t)ncomp * nbasis_full;
    std::vector<std::complex<double>> kmine, qmine;
    {
        static const int inmem_env = [](){ const char *e = std::getenv("RMG_EXX_INMEM"); return e ? std::atoi(e) : 1; }();
        static const double inmem_max = [](){ const char *e = std::getenv("RMG_EXX_INMEM_MAX_GB");
                                              return e ? std::atof(e) : 4.0; }();
        double bytes = (double)ct.num_kpts_pe * (double)(kcnt_m[my_rank] + qcnt_m[my_rank]) * (double)orb_full * 16.0;
        int ok = (kgpu_dist && inmem_env != 0 && ct.num_kpts_pe == ct.num_kpts && bytes <= inmem_max * 1.0e9) ? 1 : 0;
        MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, G.comm);
        MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, pct.kpsub_comm);
        inmem = (ok != 0);
    }
    if(inmem)
    {
        RT1 = new RmgTimer("5-Functional: Exx transpose");
        kmine.resize((size_t)ct.num_kpts_pe * (size_t)kcnt_m[my_rank] * orb_full);
        qmine.resize((size_t)ct.num_kpts_pe * (size_t)qcnt_m[my_rank] * orb_full);
        std::vector<int> ks(npes), kc(npes), qs(npes), qc(npes);
        for(int r = 0;r < npes;r++)
        {
            ks[r] = ncomp * kdsp_m[r]; kc[r] = ncomp * kcnt_m[r];
            qs[r] = ncomp * qdsp_m[r]; qc[r] = ncomp * qcnt_m[r];
        }
        for(int ik = 0; ik < ct.num_kpts_pe; ik++)
        {
            std::complex<double> *wfptr = &psi[((size_t)ik * (size_t)ct.max_states * (size_t)G.get_P0_BASIS(1)) * (size_t)ncomp];
            // As in WriteWfsToSingleFile: filter (keeping the originals in the upper half of the orbital
            // storage), use, then copy the originals back.
            filter_wfgrid(wfptr, ct.exx_filter_fraction);
            StatesToFull(wfptr, ks, kc, kmine.data() + (size_t)ik * (size_t)kcnt_m[my_rank] * orb_full);
            StatesToFull(wfptr, qs, qc, qmine.data() + (size_t)ik * (size_t)qcnt_m[my_rank] * orb_full);
            if(ct.exx_filter_fraction < 1.0)
            {
                std::memcpy(wfptr, &wfptr[(size_t)nstates * (size_t)ncomp * (size_t)G.get_P0_BASIS(1)],
                        (size_t)nstates * (size_t)G.get_P0_BASIS(1) * sizeof(std::complex<double>) * (size_t)ncomp);
            }
        }
        delete RT1;
    }
    else
    {
        // Write serial wavefunction files. May need to do some numa optimization here at some point
        RT1 = new RmgTimer("5-Functional: Exx writewfs");
        WriteWfsToSingleFile();
        delete RT1;
    }

    for(int ik = 0; ik < ct.num_kpts_pe; ik++)
    {
        int ik_glob = ik + pct.kstart;
        // Mmap wavefunction array
        std::string filename = wavefile + "_spin"+std::to_string(pct.spinpe) + "_kpt" + std::to_string(ik_glob);
        if(!inmem)
        {
            RT1 = new RmgTimer("5-Functional: mmap");
            serial_fd = open(filename.c_str(), O_RDONLY, (mode_t)0600);
            if(serial_fd < 0)
                throw RmgFatalException() << "Error! Could not open " << filename << " . Terminating.\n";
            delete RT1;

            psi_s = (std::complex<double> *)mmap(NULL, length, PROT_READ, MAP_PRIVATE, serial_fd, 0);
        }

        // Save a copy of vexx in the upper part of the orbital storage
        RT1 = new RmgTimer("5-Functional: Exx save vexx");
        std::complex<double> *prev_vexx = &psi[((size_t)ik * (size_t)ct.max_states + (size_t)nstates) * (size_t)ncomp * (size_t)pbasis];
        size_t pstop = (size_t)nstates * (size_t)ncomp * (size_t)pbasis;
        std::complex<double> *cur_vexx = &vexx[(size_t)ik * (size_t)ct.run_states * (size_t)ncomp * (size_t)pbasis];
        for(size_t idx=0;idx < pstop;idx++)
        {
            prev_vexx[idx] = cur_vexx[idx];
            cur_vexx[idx] = 0.0;
        }
        delete RT1;


        // The rows are distributed over the ranks: in round r rank s builds the whole row i = r*npes + s
        // (sum over all occupied j), and one MPI_Ialltoallv gives every rank its block of the npes rows.
        // Each row is built once, instead of every rank adding its share of the j to every row and the
        // full rows being summed with a reduce-scatter.
        size_t kofs = (size_t)ik * (size_t)ct.run_states * (size_t)ncomp * (size_t)pbasis;
        int nrounds = (nstates + npes - 1) / npes;
        auto add_round = [&](int rr) {
            std::complex<double> *rb = rbuf[rr % 2];
            for(int s = 0;s < npes;s++)
            {
                int ir = rr * npes + s;
                if(ir >= nstates) break;
                std::complex<double> *vr = &vexx[kofs + (size_t)ir * (size_t)ncomp * (size_t)pbasis];
                std::complex<double> *src = &rb[(size_t)s * (size_t)ncomp * (size_t)pbasis];
#pragma omp parallel for
                for(size_t idx = 0;idx < (size_t)ncomp * (size_t)pbasis;idx++) vr[idx] += src[idx];
            }
        };

        // With the GPU rows, this rank's outer orbitals go to the device once for the k-point and the rows
        // are summed over q there; they are exchanged once, after the last q-point.
        bool gpu_rows = false;
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
        if(kgpu && kgpu_dist)
        {
            // Every rank reads a block of the k-point's states and they are gathered, once per k-point.
            RT1 = new RmgTimer("5-Functional: Exx share k states");
            int kblk = (nstates + npes - 1) / npes;
            std::vector<int> kcnt(npes), kdsp(npes);
            for(int r = 0;r < npes;r++)
            {
                kdsp[r] = std::min(r * kblk, nstates);
                kcnt[r] = std::min((r + 1) * kblk, nstates) - kdsp[r];
            }
            if(inmem)
                std::memcpy(&krows[(size_t)kdsp[my_rank] * orb_full], kmine.data() + (size_t)ik * (size_t)kcnt_m[my_rank] * orb_full,
                            (size_t)kcnt[my_rank] * orb_full * sizeof(std::complex<double>));
            else
                read_states(serial_fd, filename, krows, kdsp[my_rank], kcnt[my_rank]);
            rmg::sync_device();
            gather_states(krows, kcnt, kdsp, kblk);
            delete RT1;
            RT1 = new RmgTimer("5-Functional: Exx gpu upload rows");
            kgpu->BeginK(nstates);
            for(int i = 0;i < nstates;i++) kgpu->LoadRow(i, &krows[(size_t)i * (size_t)ncomp * nbasis_full]);
            gpu_rows = true;
            gfac_async_rows = kgpu_overlap;
            delete RT1;
        }
        else if(kgpu)
        {
            RT1 = new RmgTimer("5-Functional: Exx gpu upload rows");
            int nmine = 0;
            for(int r = 0;r < nrounds;r++) if(r * npes + my_rank < nstates) nmine = r + 1;
            kgpu->BeginK(nmine);
            for(int r = 0;r < nmine;r++)
                kgpu->LoadRow(r, &psi_s[(size_t)(r * npes + my_rank) * (size_t)ncomp * pwave->pbasis]);
            gpu_rows = true;
            gfac_async_rows = kgpu_overlap;
            delete RT1;
        }
#endif

        RT1 = new RmgTimer("5-Functional: Exx barriers");
        MPI_Barrier(G.comm);
        delete RT1;

        int nq_used = 0;
        for(int iq = 0; iq < ct.klist.num_k_all; iq++)
        {
            // With a coarse q-mesh keep only the k-points k' for which k-k' lies on it.
            if(subsample_q)
            {
                bool on_qmesh = true;
                for(int d=0;d < 3;d++)
                {
                    double dk = (ct.kp[ik_glob].kpt[d] - ct.klist.k_all_xtal[iq][d]) * (double)ct.qpoint_mesh[d];
                    if(std::abs(dk - std::round(dk)) > 1.0e-5) on_qmesh = false;
                }
                if(!on_qmesh) continue;
            }
            nq_used++;

            int ikindex = ct.klist.k_map_index[iq];
            int isym = ct.klist.k_map_symm[iq];
            int isyma = std::abs(isym) -1;


            kq[0] = ct.kp[ik_glob].kpt[0] - ct.klist.k_all_xtal[iq][0];
            kq[1] = ct.kp[ik_glob].kpt[1] - ct.klist.k_all_xtal[iq][1];
            kq[2] = ct.kp[ik_glob].kpt[2] - ct.klist.k_all_xtal[iq][2];
            double v0, v1, v2;

            v0 = kq[0] *Rmg_L.b0[0] + kq[1] *Rmg_L.b1[0] + kq[2] *Rmg_L.b2[0];
            v1 = kq[0] *Rmg_L.b0[1] + kq[1] *Rmg_L.b1[1] + kq[2] *Rmg_L.b2[1];
            v2 = kq[0] *Rmg_L.b0[2] + kq[1] *Rmg_L.b1[2] + kq[2] *Rmg_L.b2[2];

            kq[0] = v0 * twoPI;
            kq[1] = v1 * twoPI;
            kq[2] = v2 * twoPI;


            RT1 = new RmgTimer("5-Functional: Exx gfac");
            setup_gfac(kq);
            delete RT1;

            std::string filename_q = wavefile + "_spin"+std::to_string(pct.spinpe) + "_kpt" + std::to_string(ikindex);
            int serial_fd_q = -1;
            if(!inmem)
            {
                RT1 = new RmgTimer("5-Functional: mmap");
                serial_fd_q = open(filename_q.c_str(), O_RDONLY, (mode_t)0600);
                if(serial_fd_q < 0)
                    throw RmgFatalException() << "Error! Could not open " << filename_q << " . Terminating.\n";
                delete RT1;
            }

            RT1 = new RmgTimer("5-Functional: Exx barriers");
            MPI_Barrier(G.comm);
            delete RT1;


            // rotate wavefunctions for q point from symmetry-related k point.
            // define exp(-i (k-q) r) 
            int nx_grid = G.get_NX_GRID(1);
            int ny_grid = G.get_NY_GRID(1);
            int nz_grid = G.get_NZ_GRID(1);

            int nbasis = nx_grid * ny_grid * nz_grid;
            RT1 = new RmgTimer("5-Functional: Exx read and rotate q");
            // Each rank reads a contiguous block of the occupied states of q, one pread per state (much faster
            // than faulting the pages of a mmap in from the file system), and rotates them into psi_q. Unless
            // the GPU rows use distributed q blocks, they are then gathered so every rank has all of them;
            // either way each k-point group reads the file only once.
            int sblk = (nstates_occ + npes - 1) / npes;
            std::vector<int> scnt(npes), sdsp(npes);
            for(int r = 0;r < npes;r++)
            {
                sdsp[r] = std::min(r * sblk, nstates_occ);
                scnt[r] = std::min((r + 1) * sblk, nstates_occ) - sdsp[r];
            }
            for(int st = sdsp[my_rank]; st < sdsp[my_rank] + scnt[my_rank]; st++)
            {
                // Source state: from this rank's in-memory q block of the irreducible k-point, or read.
                const std::complex<double> *qsrc = qraw;
                if(inmem)
                    qsrc = qmine.data() + ((size_t)ikindex * (size_t)qcnt_m[my_rank] + (size_t)(st - qdsp_m[my_rank])) * orb_full;
                size_t want = inmem ? 0 : (size_t)ncomp * (size_t)nbasis * sizeof(std::complex<double>);
                off_t fofs = (off_t)st * (off_t)want;
                char *rp = (char *)qraw;
                while(want > 0)
                {
                    ssize_t got = pread(serial_fd_q, rp, want, fofs);
                    if(got <= 0)
                        throw RmgFatalException() << "Error! Could not read " << filename_q << " . Terminating.\n";
                    rp += got;
                    fofs += got;
                    want -= (size_t)got;
                }
                std::complex<double> *dst = &psi_q[(size_t)st * (size_t)ncomp * (size_t)nbasis];
#pragma omp parallel for
                for (int ix = 0; ix < nx_grid; ix++) {
                    int ixx, iyy, izz;
                    for (int iy = 0; iy < ny_grid; iy++) {
                        for (int iz = 0; iz < nz_grid; iz++) {
                            symm_ijk(&Rmg_Symm->sym_rotate[isyma *9], &Rmg_Symm->ftau_wave[isyma*3], ix, iy, iz, ixx, iyy, izz, nx_grid, ny_grid, nz_grid);
                            size_t isrc = (size_t)ixx * ny_grid * nz_grid + (size_t)iyy * nz_grid + izz;
                            size_t idst = (size_t)ix * ny_grid * nz_grid + (size_t)iy * nz_grid + iz;
                            if(ncomp == 1)
                            {
                                std::complex<double> val = qsrc[isrc];
                                dst[idst] = (isym >= 0) ? val : std::conj(val);
                            }
                            else
                            {
                                // Spinor: the spin part is rotated too, with the same convention as the
                                // Wannier90 interface (Interfaces/Wannier.cpp). With time reversal (isym < 0)
                                // the rotated spinor (u, d) becomes (-conj(d), conj(u)).
                                std::complex<double> up = qsrc[isrc];
                                std::complex<double> dn = qsrc[(size_t)nbasis + isrc];
                                if(isym < 0)
                                {
                                    std::complex<double> up_rot = std::conj(Rmg_Symm->rot_spin_wave[isyma][0][0]) * up +
                                                                  std::conj(Rmg_Symm->rot_spin_wave[isyma][0][1]) * dn;
                                    std::complex<double> dn_rot = std::conj(Rmg_Symm->rot_spin_wave[isyma][1][0]) * up +
                                                                  std::conj(Rmg_Symm->rot_spin_wave[isyma][1][1]) * dn;
                                    dst[idst] = -std::conj(dn_rot);
                                    dst[(size_t)nbasis + idst] = std::conj(up_rot);
                                }
                                else
                                {
                                    dst[idst] = Rmg_Symm->rot_spin_wave[isyma][0][0] * up + Rmg_Symm->rot_spin_wave[isyma][0][1] * dn;
                                    dst[(size_t)nbasis + idst] = Rmg_Symm->rot_spin_wave[isyma][1][0] * up + Rmg_Symm->rot_spin_wave[isyma][1][1] * dn;
                                }
                            }
                        }
                    }
                }
            }
            delete RT1;

            // Distributed q blocks keep only this rank's block of the q states; otherwise every rank gets all.
            if(!kgpu_dist)
            {
                RT1 = new RmgTimer("5-Functional: Exx share q states");
                // psi_q is host memory; with overlapped GPU rows the device may still be busy with the
                // previous q-point, which a device-wide synchronisation here would wait for.
                if(!(gpu_rows && kgpu_overlap)) rmg::sync_device();
                gather_states(psi_q, scnt, sdsp, sblk);
                if(!(gpu_rows && kgpu_overlap)) rmg::sync_device();
                delete RT1;
            }

            MPI_Request req=MPI_REQUEST_NULL;
            MPI_Status mrstatus;
            int flag=0;

            // The occupied states j and their weights.
            std::vector<int> allj;
            std::vector<double> cj;
            for(int j = 0;j < nstates_occ;j++)
            {
                allj.push_back(j);
                cj.push_back(scale * occ_norm * occ_k[(size_t)ikindex*nstates + j] / (double)num_q);
            }
            bool dev_rows = false;
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
            if(gpu_rows)
            {
                // With RMG_EXX_GPU_OVERLAP=1 the rows of the previous q-point may still be running: time
                // spent here is GPU work the host did not hide behind reading and sharing this q-point.
                RT1 = new RmgTimer("5-Functional: Exx gpu wait rows");
                kgpu->Wait();
                delete RT1;
                RT1 = new RmgTimer("5-Functional: Exx gpu upload q states");
                if(kgpu_dist)
                    kgpu->SetQ(&psi_q[(size_t)sdsp[my_rank] * (size_t)ncomp * nbasis_full], scnt[my_rank],
                               cj.data() + sdsp[my_rank], gfac_dev);
                else
                    kgpu->SetQ(psi_q, nstates_occ, cj.data(), gfac_dev);
                delete RT1;
                RT1 = new RmgTimer("5-Functional: Exx potential fft");
                kgpu->AccumulateRows();
                if(!kgpu_overlap) kgpu->Wait();
                delete RT1;
            }
#endif
#if SYCL_ENABLED
            RT1 = new RmgTimer("5-Functional: Exx gpu upload q states");
            // The device rows do not handle spinors yet. Not needed when ExxGpuKpoint holds the rows.
            if(ncomp == 1 && !gpu_rows) dev_rows = sycl_vexx_upload(psi_q, allj);
            delete RT1;
#endif

            for(int r = 0;!gpu_rows && r < nrounds;r++)
            {
                int i = r * npes + my_rank;
                RmgTimer *RT1 = new RmgTimer("5-Functional: Exx potential fft");
                if(i < nstates)
                {
                    std::complex<double> *psi_i = &psi_s[(size_t)i*(size_t)ncomp*pwave->pbasis];
#if SYCL_ENABLED
                    if(dev_rows) sycl_vexx_row(psi_i, allj, cj, use_float_fft, vexx_global, &req);
#endif
                    // Host path: the pair FFTs of up to pvec.size() states at a time, then the accumulation in
                    // parallel over the grid in a fixed order (no critical section, reproducible sums).
                    if(!dev_rows) std::fill(vexx_global, vexx_global + (size_t)ncomp * pwave->pbasis, 0.0);
                    size_t nslot = pvec.size();
                    for(size_t c0 = 0;!dev_rows && c0 < allj.size();c0 += nslot)
                    {
                        size_t nc = std::min(nslot, allj.size() - c0);
#pragma omp parallel for schedule(dynamic)
                        for(size_t c = 0;c < nc;c++)
                        {
#if CUDA_ENABLED
                            gpuSetDevice(ct.cu_dev);
#endif
#if HIP_ENABLED
                            gpuSetDevice(ct.hip_dev);
#endif
                            std::complex<double> *psi_j = &psi_q[(size_t)allj[c0+c]*(size_t)ncomp*pwave->pbasis];
                            if(use_float_fft)
                                fftpair(psi_i, psi_j, pvec[c], wvec[c], gfac);
                            else
                                fftpair(psi_i, psi_j, pvec[c], gfac);
                        }
                        MPI_Test(&req, &flag, &mrstatus);
#pragma omp parallel for
                        for(size_t idx = 0;idx < pwave->pbasis;idx++)
                        {
                            for(int ic = 0;ic < ncomp;ic++)
                            {
                                size_t cofs = (size_t)ic * pwave->pbasis + idx;
                                std::complex<double> sum = 0.0;
                                for(size_t c = 0;c < nc;c++)
                                {
                                    std::complex<double> x = use_float_fft ? (std::complex<double>)wvec[c][idx] : pvec[c][idx];
                                    sum += cj[c0+c] * x * psi_q[(size_t)allj[c0+c]*(size_t)ncomp*pwave->pbasis + cofs];
                                }
                                vexx_global[cofs] += sum;
                            }
                        }
                    }
                }
                else
                {
                    std::fill(vexx_global, vexx_global + (size_t)ncomp * pwave->pbasis, 0.0);
                }
                delete RT1;

                RT1 = new RmgTimer("5-Functional: Exx remap and reduce");
                Remap(vexx_global, sbuf[r % 2], ncomp);
                // The previous round has to be in place before its buffers are reused.
                MPI_Wait(&req, &mrstatus);
                if(r) add_round(r - 1);
                rmg::sync_device();
                MPI_Ialltoallv(sbuf[r % 2], scounts.data(), sdispls.data(), MPI_DOUBLE_COMPLEX,
                               rbuf[r % 2], rcounts.data(), rdispls.data(), MPI_DOUBLE_COMPLEX, G.comm, &req);
                rmg::sync_device();
                delete RT1;
            }

            // Wait for the last round and copy it into place
            if(!gpu_rows)
            {
                MPI_Wait(&req, &mrstatus);
                add_round(nrounds - 1);
            }


            if(serial_fd_q >= 0) close(serial_fd_q);
        }

        if(nq_used != num_q)
            throw RmgFatalException() << "Exx found " << nq_used << " q-points for k-point " << ik_glob
                << " but expected " << num_q << ". Check kpoint_mesh, kpoint_is_shift and exx_qpoint_mesh.\n";

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
        // Distributed q blocks: every rank holds its partial sums of all rows. Sum them over the ranks and
        // give every rank its subdomain of each row: a reduce-scatter over chunks of rs_rows rows, each row
        // remapped by destination rank.
        if(gpu_rows && kgpu_dist)
        {
            RT1 = new RmgTimer("5-Functional: Exx gpu wait rows");
            kgpu->Wait();
            delete RT1;
            gfac_async_rows = false;
            RT1 = new RmgTimer("5-Functional: Exx remap and reduce");
            std::complex<double> *rrecv = rbuf[0];
            std::vector<int> rsc(npes);
            for(int i0 = 0;i0 < nstates;i0 += rs_rows)
            {
                int nc = std::min(rs_rows, nstates - i0);
                for(int c = 0;c < nc;c++)
                {
                    kgpu->GetRow(i0 + c, vexx_global);
                    Remap(vexx_global, rs_send, ncomp, c, nc);
                }
                for(int s = 0;s < npes;s++) rsc[s] = 2 * nc * ncomp * recvcounts[s];
                rmg::sync_device();
                MPI_Reduce_scatter(rs_send, rrecv, rsc.data(), MPI_DOUBLE, MPI_SUM, G.comm);
                rmg::sync_device();
                for(int c = 0;c < nc;c++)
                {
                    std::complex<double> *vr = &vexx[kofs + (size_t)(i0 + c) * (size_t)ncomp * (size_t)pbasis];
                    std::complex<double> *src = &rrecv[(size_t)c * (size_t)ncomp * (size_t)pbasis];
#pragma omp parallel for
                    for(size_t idx = 0;idx < (size_t)ncomp * (size_t)pbasis;idx++) vr[idx] += src[idx];
                }
            }
            delete RT1;
        }
        // Distributed rows: exchange the finished rows, the same rounds as the host path.
        else if(gpu_rows)
        {
            RT1 = new RmgTimer("5-Functional: Exx gpu wait rows");
            kgpu->Wait();
            delete RT1;
            gfac_async_rows = false;
            MPI_Request req = MPI_REQUEST_NULL;
            MPI_Status mrstatus;
            for(int r = 0;r < nrounds;r++)
            {
                int i = r * npes + my_rank;
                RT1 = new RmgTimer("5-Functional: Exx remap and reduce");
                if(i < nstates)
                    kgpu->GetRow(r, vexx_global);
                else
                    std::fill(vexx_global, vexx_global + (size_t)ncomp * pwave->pbasis, 0.0);
                Remap(vexx_global, sbuf[r % 2], ncomp);
                MPI_Wait(&req, &mrstatus);
                if(r) add_round(r - 1);
                rmg::sync_device();
                MPI_Ialltoallv(sbuf[r % 2], scounts.data(), sdispls.data(), MPI_DOUBLE_COMPLEX,
                               rbuf[r % 2], rcounts.data(), rdispls.data(), MPI_DOUBLE_COMPLEX, G.comm, &req);
                rmg::sync_device();
                delete RT1;
            }
            MPI_Wait(&req, &mrstatus);
            add_round(nrounds - 1);
        }
#endif

        RT1 = new RmgTimer("5-Functional: Exx barriers");
        MPI_Barrier(G.comm);
        delete RT1;

        // munmap wavefunction array
        if(!inmem)
        {
            munmap(psi_s, length);
            close(serial_fd);
        }

        double tvexx_RMS = 0.0;
        size_t length = (size_t)nstates_occ * (size_t)ncomp * (size_t)pbasis;
        cur_vexx = &vexx[(size_t)ik * (size_t)ct.run_states * (size_t)ncomp * (size_t)pbasis];
        for(size_t idx=0;idx < length;idx++) tvexx_RMS += std::real((prev_vexx[idx] - cur_vexx[idx])*std::conj(prev_vexx[idx] - cur_vexx[idx]));
        MPI_Allreduce(MPI_IN_PLACE, &tvexx_RMS, 1, MPI_DOUBLE, MPI_SUM, this->G.comm);
        double vscale = (double)nstates_occ*(double)G.get_GLOBAL_BASIS(1);

        vexx_RMS[ct.exx_steps] += sqrt(tvexx_RMS / vscale) * ct.kp[ik_glob].kweight;

        // Damp (a < 1) or over-relax (a > 1) the outer EXX loop: use a times the change of the exchange
        // potential. Not at the first EXX step, where prev_vexx does not hold an exchange potential yet.
        if(ct.exx_steps > 0 && exx_mixing_factor() != 1.0)
        {
            double a = exx_mixing_factor();
            size_t pall = (size_t)nstates * (size_t)ncomp * (size_t)pbasis;
#pragma omp parallel for
            for(size_t idx=0;idx < pall;idx++) cur_vexx[idx] = a * cur_vexx[idx] + (1.0 - a) * prev_vexx[idx];
        }

    } // end loop over k-points

    double t1 = vexx_RMS[ct.exx_steps];
    MPI_Allreduce(MPI_IN_PLACE, &t1, 1, MPI_DOUBLE, MPI_SUM, pct.kpsub_comm);
    // The EXX convergence test in Quench must give the same answer on both spins,
    // otherwise one spin leaves the EXX loop and the other deadlocks in the next Scf.
    if(ct.nspin == 2) MPI_Allreduce(MPI_IN_PLACE, &t1, 1, MPI_DOUBLE, MPI_MAX, pct.spin_comm);
    vexx_RMS[ct.exx_steps] = t1;
    ct.vexx_rms = t1;

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    delete kgpu;
#endif
    if(krows) RmgFreeHost(krows);
    delete [] rs_send;
    delete [] vexx_global;
    delete [] qraw;

    for(int b = 0;b < 2;b++)
    {
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
        gpuFreeHost(rbuf[b]);
        gpuFreeHost(sbuf[b]);
#else
        MPI_Free_mem(rbuf[b]);
        MPI_Free_mem(sbuf[b]);
#endif
    }

    RmgFreeHost(psi_q);
    for(int tid=0;tid < ct.OMP_THREADS_PER_NODE;tid++)
    {
#if SYCL_ENABLED && RMG_SYCL_PW_FFT
        pwave->queues[tid].wait();
#endif
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
        gpuFreeHost(wvec[tid]);
        gpuFreeHost(pvec[tid]);
#else
        fftw_free(wvec[tid]);
        fftw_free(pvec[tid]);
#endif
    }

}

template void Exxbase<double>::setup_exxdiv();
template void Exxbase<std::complex<double>>::setup_exxdiv();
template <class T> void Exxbase<T>::setup_exxdiv()
{
    double dqx = 1.0/(double)ct.qpoint_mesh[0]; 
    double dqy = 1.0/(double)ct.qpoint_mesh[1]; 
    double dqz = 1.0/(double)ct.qpoint_mesh[2]; 
    double xq[3];
    double eps = 1.0e-5;
    // The 8/7 weight only applies with gamma extrapolation (QE exx_grid_init).
    double grid_factor = ct.gamma_extrapolation ? 8.0/7.0 : 1.0;
    bool on_double_grid = false;
    double alpha = 10.0/(coarse_pwaves->gcut * tpiba2);
    //    alpha = 0.833333333333;
    exxdiv = 0.0;
    if(ct.exxdiv_treatment == EXX_DIV_NONE) return;

    for(int iqx = 0; iqx < ct.qpoint_mesh[0];iqx++)
        for(int iqy = 0; iqy < ct.qpoint_mesh[1];iqy++)
            for(int iqz = 0; iqz < ct.qpoint_mesh[2];iqz++)
            {
                xq[0] = Rmg_L.b0[0] * iqx * dqx + 
                    Rmg_L.b1[0] * iqy * dqy + 
                    Rmg_L.b2[0] * iqz * dqz;
                xq[1] = Rmg_L.b0[1] * iqx * dqx + 
                    Rmg_L.b1[1] * iqy * dqy + 
                    Rmg_L.b2[1] * iqz * dqz;
                xq[2] = Rmg_L.b0[2] * iqx * dqx + 
                    Rmg_L.b1[2] * iqy * dqy + 
                    Rmg_L.b2[2] * iqz * dqz;

                for(size_t ig=0;ig < coarse_pwaves->pbasis;ig++)
                {
                    double qq, v0, v1, v2;
                    v0 = xq[0]*twoPI + coarse_pwaves->g[ig].a[0] * tpiba;
                    v1 = xq[1]*twoPI + coarse_pwaves->g[ig].a[1] * tpiba;
                    v2 = xq[2]*twoPI + coarse_pwaves->g[ig].a[2] * tpiba;
                    qq = v0*v0 + v1 * v1 + v2 * v2;
                    if (ct.gamma_extrapolation)
                    {
                        on_double_grid = true;
                        double qa0 = (v0 * Rmg_L.a0[0] + v1 * Rmg_L.a0[1] +v2 * Rmg_L.a0[2])/twoPI;
                        double qa1 = (v0 * Rmg_L.a1[0] + v1 * Rmg_L.a1[1] +v2 * Rmg_L.a1[2])/twoPI;
                        double qa2 = (v0 * Rmg_L.a2[0] + v1 * Rmg_L.a2[1] +v2 * Rmg_L.a2[2])/twoPI;
                        qa0 = qa0/2.0 * ct.qpoint_mesh[0];
                        qa1 = qa1/2.0 * ct.qpoint_mesh[1];
                        qa2 = qa2/2.0 * ct.qpoint_mesh[2];
                        if( std::abs(qa0 - std::round(qa0)) > eps )
                            on_double_grid = false;
                        if( std::abs(qa1 - std::round(qa1)) > eps )
                            on_double_grid = false;
                        if( std::abs(qa2 - std::round(qa2)) > eps )
                            on_double_grid = false;
                    }

                    if(!on_double_grid && qq > eps)
                    {
                        if(scr_type == ERFC_SCREENING)
                        {
                            exxdiv += grid_factor * std::exp(-alpha * qq)/qq * 
                                (1.0 - std::exp(-qq /4.0/erfc_scrlen/erfc_scrlen));
                        }
                        else
                        {
                            exxdiv += grid_factor * std::exp(-alpha * qq)/(qq + yukawa);
                        }

                    }
                }


            }
    MPI_Allreduce(MPI_IN_PLACE, &exxdiv, 1, MPI_DOUBLE, MPI_SUM, this->G.comm);

    if(!ct.gamma_extrapolation)
    {
        if(scr_type == ERFC_SCREENING)
            exxdiv += 1.0/4.0/erfc_scrlen/erfc_scrlen;
        else if( std::abs(yukawa) > eps )
            exxdiv += 1.0/yukawa;
        else
            exxdiv += -alpha;
    }
    exxdiv *= fourPI /(double)num_q;



    int nqq = 100000;
    double dq = 5.0/std::sqrt(alpha) /nqq;
    double aa = 0.0;
    for(int iq = 0; iq < nqq; iq++)
    {
        double qq = dq *(iq+0.5) ;
        qq = qq * qq;
        if(scr_type == ERFC_SCREENING)
        {
            aa -= std::exp(-alpha * qq) * std::exp(-qq/4.0/erfc_scrlen/erfc_scrlen) * dq;
        }
        else
        {
            aa -= std::exp(-alpha * qq) * yukawa /(qq+yukawa) * dq;
        }


    }
    aa = aa * 2.0/PI;
    aa += 1.0/std::sqrt(alpha * PI);
    exxdiv -= aa * L.get_omega();

    exxdiv *= (double)num_q;
    if(ct.verbose && pct.gridpe == 0) 
    {
        printf("\n exxdiv = %f %f %f", exxdiv, aa, alpha);
        printf("\n erfc_scrlen = %f", erfc_scrlen);
    }
}

template <class T> void Exxbase<T>::filter_wfgrid(T *psi, double factor)
{
    if(factor == 1.0) return;

    size_t wfstride = G.get_P0_BASIS(1);
    std::memcpy(&psi[(size_t)nstates * (size_t)ct.noncoll_factor * wfstride],
                psi, (size_t)nstates * (size_t)wfstride*sizeof(T)*(size_t)ct.noncoll_factor);
    T *tpsi = psi;
    for(int is=0;is < ct.noncoll_factor*nstates_occ;is++)
    {
        FftFilter(tpsi, *coarse_pwaves, factor);
        tpsi += wfstride;
    }

    // Doesn't seem to make much difference
    rmg::ortho<T> MGOrtho(nstates_occ, wfstride*ct.noncoll_factor);
    MGOrtho.orthogonalize_lowdin(psi, nstates_occ);

}

template void Exxbase<double>::Remap(double *, double *, int, int, int);
template void Exxbase<std::complex<double>>::Remap(std::complex<double> *, std::complex<double> *, int, int, int);
template <class T> void Exxbase<T>::Remap(T *inbuf, T *rbuf, int ncomp, int row, int nrows)
{
    // Remaps so we can use MPI_Reduce_scatter rather than MPI_Allreduce. With several components
    // (spinors) inbuf holds them one after the other on the full grid, and each rank's block in rbuf
    // holds its subdomain of every component, one after the other.
    int npes = G.get_NPES();
    int gdimy = G.get_NY_GRID(1);
    int gdimz = G.get_NZ_GRID(1);
    size_t ngrid = (size_t)G.get_NX_GRID(1) * (size_t)gdimy * (size_t)gdimz;

#pragma omp parallel for
    for(size_t rank=0;rank < (size_t)npes;rank++)
    {
        size_t dimx_r = (size_t)dimsx[rank]; 
        size_t dimy_r = (size_t)dimsy[rank]; 
        size_t dimz_r = (size_t)dimsz[rank]; 
        size_t offset_r = recvoffsets[rank];
        size_t xoffset_r = (size_t)xoffsets[rank];
        size_t yoffset_r = (size_t)yoffsets[rank];
        size_t zoffset_r = (size_t)zoffsets[rank];
        size_t cnt_r = dimx_r * dimy_r * dimz_r;
        for(int ic=0;ic < ncomp;ic++)
        {
            T *out = &rbuf[(size_t)nrows * (size_t)ncomp * offset_r + (size_t)row * (size_t)ncomp * cnt_r + (size_t)ic * cnt_r];
            const T *in = &inbuf[(size_t)ic * ngrid];
            for(size_t ix=0;ix < dimx_r;ix++)
            {
                for(size_t iy=0;iy < dimy_r;iy++)
                {
                    for(size_t iz=0;iz < dimz_r;iz++)
                    {
                        out[ix*dimy_r*dimz_r + iy*dimz_r + iz] = 
                            in[(ix+xoffset_r)*(size_t)gdimy*(size_t)gdimz + (iy+(size_t)yoffset_r)*(size_t)gdimz + iz + (size_t)zoffset_r];
                    }
                }
            }
        }
    }
}

template void Exxbase<double>::SetHcore(double *Hij, double *Hij_kin, int lda);
template void Exxbase<std::complex<double>>::SetHcore(std::complex<double> *Hij, std::complex<double> *Hij_kin, int lda);
template <class T> void Exxbase<T>::SetHcore(T *Hij, T *Hij_kin, int lda)
{

    Hcore.resize(ct.klist.num_k_all * ct.qmc_nband * ct.qmc_nband);
    Hcore_kin.resize(ct.klist.num_k_all * ct.qmc_nband * ct.qmc_nband);
    T *Hij_irr_k = new T[ct.num_kpts * ct.qmc_nband * ct.qmc_nband]();
    T *Hij_kin_irr_k = new T[ct.num_kpts * ct.qmc_nband * ct.qmc_nband]();

    for(int ik = 0; ik < ct.num_kpts_pe; ik++) {
        int ik_irr = ik + pct.kstart;

        for(int i = 0; i < ct.qmc_nband; i++)
            for(int j = 0; j < ct.qmc_nband; j++)
            {
                Hij_irr_k[ik_irr * ct.qmc_nband * ct.qmc_nband + i * ct.qmc_nband + j] = Hij[ik * lda * lda + i* lda + j];
                Hij_kin_irr_k[ik_irr * ct.qmc_nband * ct.qmc_nband + i * ct.qmc_nband + j] = Hij_kin[ik * lda * lda + i* lda + j];
            }
    }


    int count = ct.num_kpts * ct.qmc_nband * ct.qmc_nband * sizeof(T)/sizeof(double);
    MPI_Allreduce(MPI_IN_PLACE, (double *)Hij_irr_k, count, MPI_DOUBLE, MPI_SUM, pct.kpsub_comm);
    MPI_Allreduce(MPI_IN_PLACE, (double *)Hij_kin_irr_k, count, MPI_DOUBLE, MPI_SUM, pct.kpsub_comm);

    for(int ik = 0; ik < ct.klist.num_k_all; ik++)
    {
        int ik_irr = ct.klist.k_map_index[ik];
        for(int idx = 0; idx < ct.qmc_nband * ct.qmc_nband; idx++) {
            Hcore[ik * ct.qmc_nband * ct.qmc_nband + idx] = Hij_irr_k[ik_irr * ct.qmc_nband * ct.qmc_nband + idx];
            Hcore_kin[ik * ct.qmc_nband * ct.qmc_nband + idx] = Hij_kin_irr_k[ik_irr * ct.qmc_nband * ct.qmc_nband + idx];
        }
    }

    delete [] Hij_irr_k;
    delete [] Hij_kin_irr_k;

}

template void Exxbase<double>::write_basics(hid_t h_group, int_2d_array QKtoK2, std::vector<int> kminus);
template void Exxbase<std::complex<double>>::write_basics(hid_t h_group, int_2d_array QKtoK2, std::vector<int> kminus);
template <class T> void Exxbase<T>::write_basics(hid_t h_group, int_2d_array QKtoK2, std::vector<int> kminus)
{
    std::vector<int> dims;
    dims.resize(8, 0);
    dims[2] = ct.klist.num_k_all;
    dims[3] = ct.qmc_nband * dims[2];
    int Nalpha = std::round(ct.nel_up);
    int Nbeta = std::round(ct.nel_down);

    if(Nalpha+ Nbeta != ct.nel)
    {
        std::cout << "Napha + Nbeta != nel" << Nalpha << "  " << Nbeta << "  " << ct.nel << std::endl;
        throw RmgFatalException() << "spin up and down electron count iis wrong  \n";
    }

    dims[4] = Nalpha * dims[2];
    dims[5] = Nbeta * dims[2];
    dims[7] = 0;

    writeNumsToHDF("dims", dims, h_group);

    std::vector<double> Energies;

    Energies.push_back(ct.II * ct.klist.num_k_all);
    Energies.push_back(0.0);
    writeNumsToHDF("Energies", Energies, h_group);


    std::vector<double> kpts;
    for(int ik = 0; ik < ct.klist.num_k_all; ik++)
    {
        kpts.push_back(ct.klist.k_all_cart[ik][0]);
        kpts.push_back(ct.klist.k_all_cart[ik][1]);
        kpts.push_back(ct.klist.k_all_cart[ik][2]);
    }
    hsize_t h_dims[]={static_cast<hsize_t>(ct.klist.num_k_all),3};
    writeNumsToHDF("KPoints", kpts, h_group, 2, h_dims);

    std::vector<int> QK;
    for(int iq = 0; iq < ct.klist.num_k_all; iq++) {
        printf("\n QK %d: ", iq);
        for(int ik = 0; ik < ct.klist.num_k_all; ik++) {
            QK.push_back(QKtoK2[iq][ik]);
            printf(" %d ", QKtoK2[iq][ik]);
        }
    }
    h_dims[0]= ct.klist.num_k_all;
    h_dims[1]= ct.klist.num_k_all;
    writeNumsToHDF("QKTok2", QK, h_group, 2, h_dims);

    std::vector<int> nmoperkp;
    nmoperkp.resize(ct.klist.num_k_all, ct.qmc_nband);
    writeNumsToHDF("NMOPerKP", nmoperkp, h_group);
    writeNumsToHDF("MinusK", kminus, h_group);

}

template void Exxbase<double>::write_waves_afqmc(hid_t wf_group);
template void Exxbase<std::complex<double>>::write_waves_afqmc(hid_t wf_group);
template <class T> void Exxbase<T>::write_waves_afqmc(hid_t wf_group)
{
    hid_t msd_group = makeHDFGroup("NOMSD", wf_group);

    int M = ct.qmc_nband;
    int Nalpha = std::round(ct.nel_up);
    int Nbeta = std::round(ct.nel_down);

    if(Nalpha+ Nbeta != ct.nel) 
    {
        std::cout << "Napha + Nbeta != nel" << Nalpha << "  " << Nbeta << "  " << ct.nel << std::endl;
        throw RmgFatalException() << "spin up and down electron count iis wrong  \n";
    }

    M = M * ct.klist.num_k_all;
    Nalpha = Nalpha * ct.klist.num_k_all;
    Nbeta = Nbeta * ct.klist.num_k_all;
    int nnz = Nalpha;
    int Nd = 1;
    int walker_type = 1;

    //for spin 0
    {
        std::vector<double> psi0_alpha;

        for(int k1 = 0; k1 < ct.klist.num_k_all; k1++){
            for(int i = 0; i < ct.qmc_nband; i++)  {
                for(int k2 = 0; k2 < ct.klist.num_k_all; k2++){
                    for(int j = 0; j < Nalpha/ct.klist.num_k_all; j++) {
                        if(i == j && k1 == k2) {
                            psi0_alpha.push_back(1.0);
                            psi0_alpha.push_back(0.0);
                        }
                        else {
                            psi0_alpha.push_back(0.0);
                            psi0_alpha.push_back(0.0);
                        }

                    }
                }
            }
        }

        hsize_t dims[]={static_cast<hsize_t>(M), static_cast<hsize_t>(Nalpha), 2};
        writeNumsToHDF("Psi0_alpha", psi0_alpha, msd_group, 3, dims);

        hid_t T0_group = makeHDFGroup("PsiT_0", msd_group);
        hsize_t dims_t0[]={static_cast<hsize_t>(nnz),2};
        std::vector<double> t0_data;
        for(int i = 0; i < nnz; i++) {
            t0_data.push_back(1.0);
            t0_data.push_back(0.0);
        }
        writeNumsToHDF("data_", t0_data, T0_group, 2, dims_t0);

        std::vector<int> dims_t;
        dims_t.push_back(Nalpha);
        dims_t.push_back(M);
        dims_t.push_back(nnz);
        writeNumsToHDF("dims", dims_t, T0_group);

        std::vector<int> jdata, ptr_begin, ptr_end;

        for(int k2 = 0; k2 < ct.klist.num_k_all; k2++){
            for(int j = 0; j < Nalpha/ct.klist.num_k_all; j++) {
                jdata.push_back(k2 * ct.qmc_nband + j);
            }
        }

        for(int i = 0; i < nnz; i++) {
            ptr_begin.push_back(i);
            ptr_end.push_back(i+1);
        }
        writeNumsToHDF("jdata_", jdata, T0_group);
        writeNumsToHDF("pointers_begin_", ptr_begin, T0_group);
        writeNumsToHDF("pointers_end_", ptr_end, T0_group);
    }

    std::vector<double> coef;
    for(int i = 0; i < Nd; i++) {
        coef.push_back(1.0);
        coef.push_back(0.0);
    }

    hsize_t dims_c[]={static_cast<hsize_t>(Nd), 2};

    writeNumsToHDF("ci_coeffs", coef, msd_group, 2, dims_c);
    std::vector<int> dims_v5;
    int dims_5[]={M, Nalpha, Nbeta, walker_type, Nd};
    for(int i = 0; i < 5; i++) dims_v5.push_back(dims_5[i]);

    writeNumsToHDF("dims", dims_v5, msd_group);

    //for spin 1
    if(ct.nspin == 2)
    {
        std::vector<double> psi0_beta;
        for(int k1 = 0; k1 < ct.klist.num_k_all; k1++){
            for(int i = 0; i < ct.qmc_nband; i++)  {
                for(int k2 = 0; k2 < ct.klist.num_k_all; k2++){
                    for(int j = 0; j < Nbeta/ct.klist.num_k_all; j++) {
                        if(i == j && k1 == k2) {
                            psi0_beta.push_back(1.0);
                            psi0_beta.push_back(0.0);
                        }
                        else {
                            psi0_beta.push_back(0.0);
                            psi0_beta.push_back(0.0);
                        }

                    }
                }

            }
        }
        hsize_t dims[]={static_cast<hsize_t>(M), static_cast<hsize_t>(Nbeta), 2};
        writeNumsToHDF("Psi0_beta", psi0_beta, msd_group, 3, dims);

        hid_t T1_group = makeHDFGroup("PsiT_1", msd_group);
        hsize_t dims_t1[]={static_cast<hsize_t>(nnz),2};
        std::vector<double> t1_data;
        for(int i = 0; i < nnz; i++) {
            t1_data.push_back(1.0);
            t1_data.push_back(0.0);
        }
        writeNumsToHDF("data_", t1_data, T1_group, 2, dims_t1);

        std::vector<int> dims_t;
        dims_t.push_back(Nbeta);
        dims_t.push_back(M);
        dims_t.push_back(nnz);
        writeNumsToHDF("dims", dims_t, T1_group);

        std::vector<int> jdata, ptr_begin, ptr_end;
        for(int k2 = 0; k2 < ct.klist.num_k_all; k2++){
            for(int j = 0; j < Nbeta/ct.klist.num_k_all; j++) {
                jdata.push_back(k2 * ct.qmc_nband + j);
            }
        }
        for(int i = 0; i < nnz; i++) {
            ptr_begin.push_back(i);
            ptr_end.push_back(i+1);
        }
        writeNumsToHDF("jdata_", jdata, T1_group);
        writeNumsToHDF("pointers_begin_", ptr_begin, T1_group);
        writeNumsToHDF("pointers_end_", ptr_end, T1_group);
    }
}

template void Exxbase<double>::WriteForAFQMC_gamma2complex(std::string &hdf_filename, int ns_occ, int Nchol, int Nup, int Ndown,
        std::vector<double> eigs, std::vector<double> &CholVec, std::vector<double> &Hcore, std::vector<double> &Hcore_kin);
template void Exxbase<std::complex<double>>::WriteForAFQMC_gamma2complex(std::string &hdf_filename, int ns_occ, int Nchol, int Nup, int Ndown,
        std::vector<double> eigs, std::vector<double> &CholVec, std::vector<double> &Hcore, std::vector<double> &Hcore_kin);
template <class T> void Exxbase<T>::WriteForAFQMC_gamma2complex(std::string &hdf_filename, int ns_occ, int Nchol, int Nup, int Ndown,
        std::vector<double> eigs, std::vector<double> &CholVec, std::vector<double> &Hcore, std::vector<double> &Hcore_kin)
{
    hid_t h5file = 0;
    hid_t hamil_group = 0;
    hid_t wf_group = 0;
    hid_t kpf_group = 0;

    hdf_filename += ".h5";
    remove(hdf_filename.c_str());
    h5file = H5Fcreate(hdf_filename.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    hamil_group = makeHDFGroup("Hamiltonian", h5file);
    wf_group = makeHDFGroup("Wavefunction", h5file);
    kpf_group = makeHDFGroup("KPFactorized", hamil_group);

    int_2d_array QKtoK2;
    std::vector<int> kminus;
    QKtoK2.resize(boost::extents[1][1]);
    kminus.resize(1, -1);
    QKtoK2[0][0] = 0;
    kminus[0] = 0;
    write_basics(hamil_group, QKtoK2, kminus);
    write_waves_afqmc(wf_group);

    hsize_t h_dims[3];
    h_dims[0] = 1;
    h_dims[1] = ns_occ * ns_occ * Nchol;
    h_dims[2] = 2;
    std::string kpfac = "L0";
    std::vector<double> temp_data;
    for(hsize_t i = 0; i < h_dims[1]; i++)
    {
        temp_data.push_back(CholVec[i]);
        temp_data.push_back(0.0);
    }

    writeNumsToHDF(kpfac, temp_data, kpf_group, 3, h_dims);

    writeNumsToHDF("NCholPerKP", Nchol, hamil_group);
    std::vector<double> hcore;
    hcore.resize(ns_occ * ns_occ * 2);
    h_dims[0] = ns_occ;
    h_dims[1] = ns_occ;
    h_dims[2] = 2;
    for(int idx = 0; idx < ns_occ * ns_occ; idx++) {
        hcore[2*idx + 0] = std::real(Hcore[idx]);
        hcore[2*idx + 1] = std::imag(Hcore[idx]);
    }

    std::string hkp = "H1_kp0";
    writeNumsToHDF(hkp, hcore, hamil_group, 3, h_dims);
    for(int idx = 0; idx < ns_occ * ns_occ; idx++) {
        hcore[2*idx + 0] = std::real(Hcore_kin[idx]);
        hcore[2*idx + 1] = std::imag(Hcore_kin[idx]);
    }

    hkp = "H1_kin_kp0";
    writeNumsToHDF(hkp, hcore, hamil_group, 3, h_dims);
    H5Fclose(h5file);

}

