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

#if HIP_ENABLED || CUDA_ENABLED

#include <complex>
#include <vector>
#if HIP_ENABLED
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
// For one q-point the occupied orbitals psi_j (j < nocc, ncomp spinor components each, full
// nx*ny*nz grid) and their weights w_j are loaded once with SetQ. Row then computes, for one outer
// orbital psi_i, the whole row of the exchange operator
//
//     v_i[c][r] = sum_j w_j * IFFT( gfac * FFT( sum_c' psi_i[c'] conj(psi_j[c']) ) )[r] * psi_j[c][r]
//
// with batched in-place complex transforms (unnormalised, as in Pw), the pair densities, the kernel
// multiply and the accumulation all on the device; only psi_i goes up and the row comes back.
// The weights carry the -1/N normalisation and the occupation factors (cj in Vexx), and gfac is the
// device copy of the Coulomb kernel for this k-q (Exxbase::gfac_dev, refreshed by setup_gfac).
//
// Single precision applies to the transforms only: orbitals and accumulators stay in double.
class ExxGpuKpoint
{
public:
    // max_occ: largest number of occupied orbitals loaded by SetQ. max_batch: largest number of
    // transforms per batch (RMG_EXX_GPU_BATCH or 32 by default; reduced to fit device memory).
    ExxGpuKpoint(int nx, int ny, int nz, int ncomp, int max_occ, bool single_precision, int max_batch);
    ~ExxGpuKpoint(void);

    ExxGpuKpoint(const ExxGpuKpoint &) = delete;
    ExxGpuKpoint &operator=(const ExxGpuKpoint &) = delete;

    // The device path is used unless the environment variable RMG_EXX_KPOINT_GPU is set to 0.
    static bool Enabled(void);
    // RMG_EXX_GPU_BATCH if set, otherwise 32.
    static int DefaultMaxBatch(void);
    // Whether the q orbitals, one row, its accumulator and at least one transform fit in about 3/4 of
    // the free device memory. Local decision: callers must agree over ranks.
    static bool Fits(int nx, int ny, int nz, int ncomp, int max_occ, bool single_precision);

    // Loads the occupied orbitals of one q-point (nocc * ncomp * nx*ny*nz complex values, component
    // major per orbital as in Vexx's psi_q), their weights, and the device kernel pointer.
    void SetQ(const std::complex<double> *psi_q_host, int nocc, const double *w_host, const double *gfac_dev);

    // Computes row v_i for psi_i (ncomp * nx*ny*nz complex values) into row_host (same size,
    // overwritten).
    void Row(const std::complex<double> *psi_i_host, std::complex<double> *row_host);

    int BatchSize(void) const { return batch; }

private:
    int nx, ny, nz, ncomp, maxocc, nocc = 0, batch = 1;
    size_t npts;
    bool single;

    exxk_stream_t stream = nullptr;
    const double *d_gfac = nullptr;
    double *d_psiq = nullptr;      // maxocc * ncomp * npts complex (interleaved re, im)
    double *d_psii = nullptr;      // ncomp * npts complex
    double *d_acc = nullptr;       // ncomp * npts complex
    double *d_w = nullptr;         // maxocc
    void *d_work = nullptr;        // batch * npts complex, float or double
    void *d_fftwork = nullptr;
    size_t fftwork_size = 0;
    std::complex<double> *h_stage = nullptr;  // pinned, ncomp * npts

    struct Plans
    {
#if HIP_ENABLED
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
    void fft_forward(Plans &pl);
    void fft_inverse(Plans &pl);
    void release(void);
};

#endif
#endif
