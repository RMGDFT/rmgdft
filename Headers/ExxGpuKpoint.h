/*
 *
 * Copyright 2026 The RMG Project Developers. See the COPYRIGHT file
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

#ifndef RMG_ExxGpuKpoint_H
#define RMG_ExxGpuKpoint_H 1

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED

#include <complex>
#include <memory>
#include <vector>
#if SYCL_ENABLED
    #include <sycl/sycl.hpp>
    #if __has_include(<oneapi/mkl/dft.hpp>)
        #include <oneapi/mkl/dft.hpp>
    #else
        #include <oneapi/mkl/dfti.hpp>
    #endif
    typedef sycl::queue *exxk_stream_t;
#elif HIP_ENABLED
    #include <hip/hip_runtime.h>
    #include <rocfft/rocfft.h>
    typedef hipStream_t exxk_stream_t;
#else
    #include <cuda_runtime.h>
    #include <cufft.h>
    typedef cudaStream_t exxk_stream_t;
#endif

// k-point exact exchange rows on the GPU (used by Exxbase<std::complex<double>>::Vexx).
// The same source builds with HIP/rocFFT and with CUDA/cuFFT.
//
// For one k-point, BeginK and LoadRow put the outer orbitals psi_i of the rows this rank works on
// on the device and clear one accumulator per row. For every q-point, SetQ loads occupied orbitals
// psi_j (j < nocc, ncomp spinor components each, full nx*ny*nz grid) and their weights w_j, and
// AccumulateRows adds their contribution to every row. Vexx uses this in two layouts: distributed rows
// (rank s holds rows i = r*npes + s and all occupied q orbitals) and distributed q blocks (every rank
// holds all rows and its own block of the q orbitals; the partial rows are summed across ranks).
// Row contribution
//
//     v_i[c][r] += sum_j w_j * IFFT( gfac * FFT( sum_c' psi_i[c'] conj(psi_j[c']) ) )[r] * psi_j[c][r]
//
// with in-place complex transforms (unnormalised, as in Pw), the pair densities, the kernel multiply
// and the accumulation all on the device. After the last q-point GetRow copies the finished rows back,
// so the rows cross the PCIe bus and the network once per k-point instead of once per (k, q).
// The weights carry the -1/N normalisation and the occupation factors (cj in Vexx), and gfac is the
// device copy of the Coulomb kernel for this k-q (Exxbase::gfac_dev, refreshed by setup_gfac).
//
// Transforms run in batches of up to BatchSize, of one row's pairs or, when nocc is at most half the
// batch, of the pairs of several rows. With rocFFT, batched plans are used only for grids
// whose dimensions factor into 2, 3, 5 and 7: for other sizes (a 92 = 4*23 grid, say) batched plan
// setup can stall, so one-transform plans (the plan Pw uses) are executed batch-size times instead.
// RMG_EXX_GPU_FFT_BATCHED=1 or 0 forces either choice.
//
// Single precision applies to the transforms only: orbitals and accumulators stay in double.
// RMG_EXX_GPU_DEBUG=1 prints plan setup and per-q timings on every rank.
class ExxGpuKpoint
{
public:
    // max_occ: largest number of occupied orbitals loaded by SetQ. max_rows: largest number of rows
    // held at once (this rank's rows of a k-point). max_batch: largest number of transforms per batch
    // (RMG_EXX_GPU_BATCH or 32 by default; reduced to fit device memory).
    ExxGpuKpoint(int nx, int ny, int nz, int ncomp, int max_occ, int max_rows, bool single_precision, int max_batch);
    ~ExxGpuKpoint(void);

    ExxGpuKpoint(const ExxGpuKpoint &) = delete;
    ExxGpuKpoint &operator=(const ExxGpuKpoint &) = delete;

    // The device path is used unless the environment variable RMG_EXX_KPOINT_GPU is set to 0.
    static bool Enabled(void);
    // RMG_EXX_GPU_BATCH if set, otherwise 32.
    static int DefaultMaxBatch(void);
    // RMG_EXX_GPU_OVERLAP=1: let the rows of one q-point run while the host prepares the next. Off by
    // default: on Frontier (Cray MPICH with GPU support) the overlapped run hung at the start, and the
    // GPU time it should hide reappeared in the next MPI_Barrier.
    static bool Overlap(void);
    // Whether the q orbitals, the rows with their accumulators and at least one transform fit in about
    // 3/4 of the free device memory. Local decision: callers must agree over ranks.
    static bool Fits(int nx, int ny, int nz, int ncomp, int max_occ, int max_rows, bool single_precision);

    // Starts a k-point with nrows rows (<= max_rows): clears their accumulators.
    void BeginK(int nrows);
    // Loads the outer orbital of row slot (ncomp * nx*ny*nz complex values, component major).
    void LoadRow(int slot, const std::complex<double> *psi_i_host);

    // Loads the occupied orbitals of one q-point (nocc * ncomp * nx*ny*nz complex values, component
    // major per orbital as in Vexx's psi_q), their weights, and the device kernel pointer.
    void SetQ(const std::complex<double> *psi_q_host, int nocc, const double *w_host, const double *gfac_dev);
    // Queues the current q-point's contribution to every row of the k-point and returns: the caller
    // either waits (default) or, with Overlap(), prepares the next q-point meanwhile. SetQ keeps its own device copy of gfac, so setup_gfac may
    // overwrite gfac_dev while the rows run; SetQ, GetRow and Wait synchronise.
    void AccumulateRows(void);
    void Wait(void);

    // Copies the accumulated row slot (ncomp * nx*ny*nz complex values) into row_host.
    void GetRow(int slot, std::complex<double> *row_host);

    int BatchSize(void) const { return batch; }
    bool BatchedFft(void) const { return batched; }

private:
    int nx, ny, nz, ncomp, maxocc, maxrows, nocc = 0, nrows = 0, batch = 1;
    size_t npts;
    bool single, batched = true;

    exxk_stream_t stream = nullptr;
    double *d_gfac = nullptr;      // npts, copy of the kernel of the current q-point
    double *d_psiq = nullptr;      // maxocc * ncomp * npts complex (interleaved re, im)
    double *d_psii = nullptr;      // maxrows * ncomp * npts complex
    double *d_acc = nullptr;       // maxrows * ncomp * npts complex
    double *d_w = nullptr;         // maxocc
    void *d_work = nullptr;        // batch * npts complex, float or double
    void *d_fftwork = nullptr;
    size_t fftwork_size = 0;
    std::complex<double> *h_stage = nullptr;  // pinned, ncomp * npts

    struct Plans
    {
#if SYCL_ENABLED
        // oneMKL DFT descriptors (one per precision; the same descriptor does both directions).
        std::shared_ptr<oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::SINGLE, oneapi::mkl::dft::domain::COMPLEX>> fs;
        std::shared_ptr<oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::DOUBLE, oneapi::mkl::dft::domain::COMPLEX>> fd;
#elif HIP_ENABLED
        rocfft_plan f = nullptr, b = nullptr;
#else
        cufftHandle f = 0, b = 0;
        bool made = false;
#endif
    };
    std::vector<std::pair<int, Plans>> plans;
#if HIP_ENABLED
    rocfft_execution_info info = nullptr;
#endif

    Plans &get_plans(int nb);
    void fft_forward(Plans &pl, int nb);
    void fft_inverse(Plans &pl, int nb);
    void row_q(int slot);
    void rows_grouped(int rows_per_batch);
    void release(void);
};

#endif
#endif
