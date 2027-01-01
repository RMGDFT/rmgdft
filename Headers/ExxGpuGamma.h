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

#ifndef RMG_ExxGpuGamma_H
#define RMG_ExxGpuGamma_H 1

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED

#include <cstddef>
#include <memory>
#include <utility>
#include <vector>
#include <mpi.h>
#if SYCL_ENABLED
    #include <sycl/sycl.hpp>
    #if __has_include(<oneapi/mkl/dft.hpp>)
        #include <oneapi/mkl/dft.hpp>
    #else
        #include <oneapi/mkl/dfti.hpp>
    #endif
    typedef sycl::queue *exx_stream_t;
#elif HIP_ENABLED
    #include <hip/hip_runtime.h>
    #include <rocfft/rocfft.h>
    typedef hipStream_t exx_stream_t;
#else
    #include <cuda_runtime.h>
    #include <cufft.h>
    typedef cudaStream_t exx_stream_t;
#endif

// Gamma point exact exchange on the GPU (used by Exxbase<double>::VexxGammaRing). The same source
// builds with HIP/rocFFT and with CUDA/cuFFT.
//
// Each MPI task owns a block of outer orbitals (rows of the exchange potential). These are
// processed in tiles of at most max_rows rows: a tile and its accumulators stay resident on the
// GPU while chunks of at most max_chunk occupied orbitals are passed around a ring of all tasks.
// At every ring step each task adds w_j * IFFT(gfac * FFT(psi_i psi_j)) * psi_j for every pair
// (i in its tile, j in the chunk it currently holds) to its tile, using batched in-place padded
// R2C/C2R transforms, while the next chunk is already in flight. Rows never need a reduction
// across tasks. Device memory does not grow with the number of states.
//
// Transfers use device buffers directly when GPU_AWARE_MPI is set and pinned host buffers otherwise
// (or when RMG_EXX_RING_HOST_MPI=1). The two device ring buffers are kept between calls, so about
// 2*max_chunk orbitals of device memory stay allocated after the first call.
//
// Typical use for one tile:
//     ResetRows is called after the tile's outer orbitals are loaded (LoadRowsSub or LoadRowsFull),
//     then for every chunk: LoadChunkSub/LoadChunkFull followed by Run,
//     then PackRowsSub (or GetRows) to bring the finished rows back.
// The *Sub functions take the pieces received from / sent to MPI_Alltoallv for one transpose sub
// step and do the reordering on the GPU; they need SetLayout. The *Full functions take whole
// orbitals reordered on the host.
class ExxGpuRing
{
public:
    // w_occ_host         weights of all nocc occupied orbitals, indexed by global state number
    // max_rows           tile size T: largest number of rows resident at once
    // max_chunk          chunk size C: largest number of occupied orbitals per ring message
    ExxGpuRing(int nx, int ny, int nz,
               const double *w_occ_host, int nocc,
               const double *gfac_packed_dev,
               bool single_precision, int max_batch, int max_rows, int max_chunk);
    ~ExxGpuRing(void);

    ExxGpuRing(const ExxGpuRing &) = delete;
    ExxGpuRing &operator=(const ExxGpuRing &) = delete;

    // The device path is used unless the environment variable RMG_EXX_GPU is set to 0.
    static bool Enabled(void);
    // Upper limit on transforms per batch: RMG_EXX_GPU_BATCH if set, otherwise 32.
    static int DefaultMaxBatch(void);
    // Free and total memory of the current device.
    static void DeviceMemory(size_t &free_bytes, size_t &total_bytes);

    // Picks T and C from the free device memory: about 3/4 of it is used, with room for up to
    // max_batch transforms plus the rocFFT work area. The environment variables RMG_EXX_ROW_TILE
    // and RMG_EXX_RING_CHUNK override the choice. Returns false if not even T = C = 1 fits.
    // Local decision: callers must agree on the minimum over ranks.
    static bool ChooseSizes(int nx, int ny, int nz, bool single_precision, int max_batch,
                            int rows_needed, int occ_needed, int &T, int &C);

    // Domain decomposition of the orbitals (per rank: subdomain size and offset, number of local
    // points and their prefix sum). Builds the device tables for the *Sub functions. Returns false,
    // without side effects, if the subdomains do not form a regular grid of slabs.
    bool SetLayout(const std::vector<int> &dimsx, const std::vector<int> &dimsy, const std::vector<int> &dimsz,
                   const std::vector<int> &xoffsets, const std::vector<int> &yoffsets, const std::vector<int> &zoffsets,
                   const std::vector<int> &recvcounts, const std::vector<size_t> &recvoffsets);

    // Orbitals u0 .. u0+nmine-1 of the tile / chunk from one transpose sub step.
    void LoadRowsSub(const double *pieces_host, int nmine, int u0);
    void LoadChunkSub(const double *pieces_host, int nmine, int u0);
    // Rows u0 .. u0+nmine-1 of the finished tile as pieces for one transpose sub step.
    void PackRowsSub(double *pieces_host, int nmine, int u0);

    // Whole orbitals reordered on the host (nx*ny*nz doubles each).
    void LoadRowsFull(const double *rows_host, int n, int row0 = 0);
    void LoadChunkFull(const double *chunk_host, int n);
    void GetRows(double *rows_host);

    // Starts a tile of n <= max_rows rows whose outer orbitals have been loaded: zeroes the rows.
    void ResetRows(int n);

    // One trip of the ring for the chunk loaded on every rank. jstart/jcount give the chunk that
    // starts on each rank of comm (global occupied state numbers).
    void Run(MPI_Comm comm, const std::vector<int> &jstart, const std::vector<int> &jcount);

    // Symmetric version: each occupied pair is computed on only one of the two ranks that see it.
    // The tile must hold all of the rank's rows, occupied rows first: rows 0 .. nocc_rows-1 are the
    // occupied states occ_row0 ... The chunk is taken from rows chunk_row0 ... with LoadChunkFromRows.
    void LoadChunkFromRows(int row0, int n);
    void RunSym(MPI_Comm comm, const std::vector<int> &jstart, const std::vector<int> &jcount,
                int nocc_rows, int occ_row0, int chunk_row0);

    int BatchSize(void) const { return batch; }

private:
    int nx, ny, nz, nzc, ystride, pbasis;
    size_t rdist, cdist;
    int ni = 0, nocc, maxrows, maxj, batch;
    bool single;

    exx_stream_t stream = nullptr;
    const double *d_gfac = nullptr;
    double *d_outer = nullptr;     // maxrows*pbasis
    double *d_acc = nullptr;       // maxrows*pbasis
    double *d_w = nullptr;         // nocc
    double *d_trav[2] = {nullptr, nullptr};   // maxj*pbasis each, owned by the persistent ring pool
    double *h_trav[2] = {nullptr, nullptr};   // pinned, only with host staging
    double *d_ain[2] = {nullptr, nullptr};    // travelling accumulators (symmetric ring), ring pool
    double *h_ain[2] = {nullptr, nullptr};    // pinned, only with host staging
    double *d_aloc = nullptr;                 // this step's accumulator contributions
    bool host_staging = true;
    // Single precision ring transfers (ring_float_transfers): chunks and accumulators travel as
    // floats; computation and accumulation stay in double.
    bool xfer_float = false;
    float *d_travf[2] = {nullptr, nullptr};   // maxj*pbasis floats each
    float *d_ainf[2] = {nullptr, nullptr};
    void *d_work = nullptr;        // batch*rdist reals
    void *d_fftwork = nullptr;
    size_t fftwork_size = 0;

    // Transpose tables (SetLayout)
    int npy = 0, npz = 0;
    int *d_slab = nullptr;
    int *d_rank_of = nullptr;
    void *d_rinfo = nullptr;

#if SYCL_ENABLED
    // oneMKL real DFT descriptors (one per precision; the same descriptor does both directions).
    struct Plans
    {
        std::shared_ptr<oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::SINGLE, oneapi::mkl::dft::domain::REAL>> fs;
        std::shared_ptr<oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::DOUBLE, oneapi::mkl::dft::domain::REAL>> fd;
    };
#elif HIP_ENABLED
    rocfft_execution_info info = nullptr;
    struct Plans { rocfft_plan f = nullptr; rocfft_plan b = nullptr; };
#else
    struct Plans { cufftHandle f = 0; cufftHandle b = 0; bool made = false; };
#endif
    std::vector<std::pair<int, Plans>> plans;   // keyed by number of transforms

    Plans &get_plans(int nb);
    void fft_forward(Plans &pl);
    void fft_inverse(Plans &pl);
    void add_block(const double *d_jblock, int j0, int nbj, int i0, int nsym, const double *d_wrow, double *d_A);
    void unpack(const double *pieces_host, double *d_stage, double *d_dest, int nmine);
    void release(void);
};

#endif
#endif
