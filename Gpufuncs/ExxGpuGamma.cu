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

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED

// One source for both GPU backends: device memory, copies and streams use RMG's gpu* wrappers
// (GpuAlloc.h) and names (rmgtypedefs.h); the FFTs use rocFFT or cuFFT (create_r2c_plans,
// fft_forward, fft_inverse). GpuAlloc.h must come before rmgtypedefs.h: the latter defines
// gpuMalloc, gpuStreamDestroy and gpuMemset(Async) as the raw runtime calls, which return a
// status that is checked here with rmg::error. The GpuAlloc.h wrappers check their own status.
#include <algorithm>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include "ExxGpuGamma.h"
#include "GpuAlloc.h"
#include "rmgtypedefs.h"
#include "rmg_error.h"
#include "gpu_launch.h"
#include "RmgTimer.h"
#include "rmg_printlog.h"
#include <chrono>
#if SYCL_ENABLED
#include <mkl_version.h>
#include <mutex>
#include <tuple>
#include <vector>
#endif

namespace {

#if SYCL_ENABLED
#elif HIP_ENABLED
void fft_check(rocfft_status st, const char *what)
{
    if(st != rocfft_status_success)
        throw std::runtime_error(std::string("ExxGpuGamma: ") + what + " failed, rocfft status " + std::to_string((int)st));
}
#else
void fft_check(cufftResult st, const char *what)
{
    if(st != CUFFT_SUCCESS)
        throw std::runtime_error(std::string("ExxGpuGamma: ") + what + " failed, cufft status " + std::to_string((int)st));
}
#endif

constexpr int THREADS = 256;

inline int grid_blocks(size_t n)
{
    size_t nb = (n + THREADS - 1) / THREADS;
    return (int)std::min(nb, (size_t)65535);
}

// Multiply each half-complex transform in the batch by the (real) Coulomb kernel.
template <typename R>
__global__ void exx_apply_gfac(R *__restrict__ data, const double *__restrict__ gfac, int npacked, size_t cdist)
{
    R *d = data + 2 * (size_t)blockIdx.y * cdist;
    for(int ig = blockIdx.x * blockDim.x + threadIdx.x; ig < npacked; ig += gridDim.x * blockDim.x)
    {
        double f = gfac[ig];
        d[2*ig]   = (R)((double)d[2*ig] * f);
        d[2*ig+1] = (R)((double)d[2*ig+1] * f);
    }
}

// Ring kernels. A batch covers pairs k0 .. k0+nb-1 of the (outer row i, inner j) grid of the
// current step, numbered row major over rows i0 .. ni-1: k = (i - i0)*nbj + j.
template <typename R>
__global__ void ring_pack(const double *__restrict__ outer, const double *__restrict__ jblk,
                          R *__restrict__ out, int k0, int nbj, int i0,
                          int ny, int nz, int pbasis, int ystride, size_t rdist)
{
    int k = k0 + blockIdx.y;
    int i = i0 + k / nbj;
    int j = k % nbj;
    const double *pi = outer + (size_t)i * (size_t)pbasis;
    const double *pj = jblk + (size_t)j * (size_t)pbasis;
    R *o = out + (size_t)blockIdx.y * rdist;
    for(int ig = blockIdx.x * blockDim.x + threadIdx.x; ig < pbasis; ig += gridDim.x * blockDim.x)
    {
        int iz = ig % nz;
        int t = ig / nz;
        int iy = t % ny;
        int ix = t / ny;
        o[((size_t)ix * ny + iy) * ystride + iz] = (R)(pi[ig] * pj[ig]);
    }
}

// acc[i][r] += w[j] * v_ij[r] * psi_j[r]. Pairs in a batch are row major, so consecutive pairs
// usually share a row; the sum is kept in a register and written out when the row changes.
// Symmetric part: for rows i < nsym (occupied rows) the same v_ij also gives the contribution of
// the pair to row j, which is added to the chunk's accumulator: A[j][r] += wrow[i] * v_ij[r] * psi_i[r].
template <typename R>
__global__ void ring_accumulate(const R *__restrict__ data, const double *__restrict__ jblk,
                                const double *__restrict__ w, double *__restrict__ acc,
                                int k0, int nb, int nbj, int i0,
                                const double *__restrict__ outer, const double *__restrict__ wrow,
                                int nsym, double *__restrict__ A,
                                int ny, int nz, int pbasis, int ystride, size_t rdist)
{
    for(int ig = blockIdx.x * blockDim.x + threadIdx.x; ig < pbasis; ig += gridDim.x * blockDim.x)
    {
        int iz = ig % nz;
        int t = ig / nz;
        int iy = t % ny;
        int ix = t / ny;
        size_t p = ((size_t)ix * ny + iy) * ystride + iz;
        int cur_i = i0 + k0 / nbj;
        double s = 0.0;
        for(int b = 0; b < nb; b++)
        {
            int k = k0 + b;
            int i = i0 + k / nbj;
            int j = k % nbj;
            if(i != cur_i)
            {
                acc[(size_t)cur_i * (size_t)pbasis + ig] += s;
                s = 0.0;
                cur_i = i;
            }
            double v = (double)data[(size_t)b * rdist + p];
            s += w[j] * v * jblk[(size_t)j * (size_t)pbasis + ig];
            if(i < nsym)
                A[(size_t)j * (size_t)pbasis + ig] += wrow[i] * v * outer[(size_t)i * (size_t)pbasis + ig];
        }
        acc[(size_t)cur_i * (size_t)pbasis + ig] += s;
    }
}

__global__ void vec_add(double *__restrict__ y, const double *__restrict__ x, size_t n)
{
    for(size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += (size_t)gridDim.x * blockDim.x)
        y[i] += x[i];
}

// Conversions for single precision ring transfers.
__global__ void vec_d2f(float *__restrict__ y, const double *__restrict__ x, size_t n)
{
    for(size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += (size_t)gridDim.x * blockDim.x)
        y[i] = (float)x[i];
}
__global__ void vec_f2d(double *__restrict__ y, const float *__restrict__ x, size_t n)
{
    for(size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += (size_t)gridDim.x * blockDim.x)
        y[i] = (double)x[i];
}

#if SYCL_ENABLED
// Batched in-place padded real transforms (D2Z/Z2D or R2C/C2R) on an nx*ny*nz grid, the same layout as the
// cuFFT and rocFFT plans: real rows of 2*(nz/2+1), unnormalised in both directions.
template <typename D> std::shared_ptr<D> make_r2c_descriptor(int nx, int ny, int nz, int nb, sycl::queue &q)
{
    std::int64_t nzc = nz / 2 + 1;
    std::int64_t ystride = 2 * nzc;
    auto d = std::make_shared<D>(std::vector<std::int64_t>{nx, ny, nz});
    d->set_value(oneapi::mkl::dft::config_param::NUMBER_OF_TRANSFORMS, (std::int64_t)nb);
    // In place (the default placement), complex conjugate-even storage (the only one of the SYCL API).
    std::vector<std::int64_t> rstrides{0, (std::int64_t)ny * ystride, ystride, 1};
    std::vector<std::int64_t> cstrides{0, (std::int64_t)ny * nzc, nzc, 1};
#if defined(INTEL_MKL_VERSION) && INTEL_MKL_VERSION >= 20250000
    d->set_value(oneapi::mkl::dft::config_param::FWD_STRIDES, rstrides);
    d->set_value(oneapi::mkl::dft::config_param::BWD_STRIDES, cstrides);
#else
    d->set_value(oneapi::mkl::dft::config_param::FWD_STRIDES, rstrides.data());
    d->set_value(oneapi::mkl::dft::config_param::BWD_STRIDES, cstrides.data());
#endif
    d->set_value(oneapi::mkl::dft::config_param::FWD_DISTANCE, (std::int64_t)nx * ny * ystride);
    d->set_value(oneapi::mkl::dft::config_param::BWD_DISTANCE, (std::int64_t)nx * ny * nzc);
    d->commit(q);
    return d;
}
#elif HIP_ENABLED
// Batched in-place padded real transforms (D2Z/Z2D or R2C/C2R) on an nx*ny*nz grid.
void create_r2c_plans(int nx, int ny, int nz, bool single, int nb,
                      rocfft_plan &f, rocfft_plan &b, size_t &work_size)
{
    size_t nzc = (size_t)(nz / 2 + 1);
    size_t ystride = 2 * nzc;
    size_t rdist = (size_t)nx * (size_t)ny * ystride;
    size_t cdist = (size_t)nx * (size_t)ny * nzc;
    size_t lengths[3] = {(size_t)nz, (size_t)ny, (size_t)nx};
    size_t rstrides[3] = {1, ystride, (size_t)ny * ystride};
    size_t cstrides[3] = {1, nzc, (size_t)ny * nzc};
    rocfft_precision prec = single ? rocfft_precision_single : rocfft_precision_double;

    rocfft_plan_description df = nullptr, db = nullptr;
    fft_check(rocfft_plan_description_create(&df), "rocfft_plan_description_create");
    fft_check(rocfft_plan_description_set_data_layout(df,
                  rocfft_array_type_real, rocfft_array_type_hermitian_interleaved,
                  nullptr, nullptr, 3, rstrides, rdist, 3, cstrides, cdist),
              "forward data layout");
    fft_check(rocfft_plan_create(&f, rocfft_placement_inplace, rocfft_transform_type_real_forward,
                                 prec, 3, lengths, (size_t)nb, df),
              "forward plan");

    fft_check(rocfft_plan_description_create(&db), "rocfft_plan_description_create");
    fft_check(rocfft_plan_description_set_data_layout(db,
                  rocfft_array_type_hermitian_interleaved, rocfft_array_type_real,
                  nullptr, nullptr, 3, cstrides, cdist, 3, rstrides, rdist),
              "inverse data layout");
    fft_check(rocfft_plan_create(&b, rocfft_placement_inplace, rocfft_transform_type_real_inverse,
                                 prec, 3, lengths, (size_t)nb, db),
              "inverse plan");

    rocfft_plan_description_destroy(df);
    rocfft_plan_description_destroy(db);

    size_t ws = 0;
    fft_check(rocfft_plan_get_work_buffer_size(f, &ws), "work buffer size");
    work_size = std::max(work_size, ws);
    fft_check(rocfft_plan_get_work_buffer_size(b, &ws), "work buffer size");
    work_size = std::max(work_size, ws);
}
#else
// Batched in-place padded real transforms (D2Z/Z2D or R2C/C2R) on an nx*ny*nz grid. The work area is
// provided by the caller (shared by all plans), as with rocFFT.
void create_r2c_plans(int nx, int ny, int nz, bool single, int nb,
                      cufftHandle &f, cufftHandle &b, size_t &work_size)
{
    long long nzc = nz / 2 + 1;
    long long ystride = 2 * nzc;
    long long rdist = (long long)nx * ny * ystride;
    long long cdist = (long long)nx * ny * nzc;
    long long n[3] = {nx, ny, nz};
    long long rembed[3] = {nx, ny, ystride};
    long long cembed[3] = {nx, ny, nzc};
    size_t ws = 0;

    fft_check(cufftCreate(&f), "cufftCreate");
    fft_check(cufftSetAutoAllocation(f, 0), "cufftSetAutoAllocation");
    fft_check(cufftMakePlanMany64(f, 3, n, rembed, 1, rdist, cembed, 1, cdist,
                                  single ? CUFFT_R2C : CUFFT_D2Z, nb, &ws), "forward plan");
    work_size = std::max(work_size, ws);

    fft_check(cufftCreate(&b), "cufftCreate");
    fft_check(cufftSetAutoAllocation(b, 0), "cufftSetAutoAllocation");
    fft_check(cufftMakePlanMany64(b, 3, n, cembed, 1, cdist, rembed, 1, rdist,
                                  single ? CUFFT_C2R : CUFFT_Z2D, nb, &ws), "inverse plan");
    work_size = std::max(work_size, ws);
}
#endif

// Transpose support. The domain decomposition is a regular px*py*pz grid of slabs. slab[] maps a
// global x, y or z index to its slab (x entries, then y, then z) and rank_of[] maps a slab triple
// to the rank that owns it. Data exchanged with MPI_Alltoallv is laid out by source/destination
// rank: for a sub step of nmine orbitals, rank q's part starts at nmine*off(q) and holds, per
// orbital, cnt(q) values of q's subdomain in its local [ix][iy][iz] order.
struct RankInfo
{
    int dx, dy, dz, xo, yo, zo, cnt, pad;
    size_t off;
};

__device__ inline size_t xfer_index(int g, int k, int nmine, int nx, int ny, int nz,
                                    const int *__restrict__ slab, const int *__restrict__ rank_of,
                                    int npy, int npz, const RankInfo *__restrict__ ri)
{
    int iz = g % nz;
    int t = g / nz;
    int iy = t % ny;
    int ix = t / ny;
    int q = rank_of[(slab[ix] * npy + slab[nx + iy]) * npz + slab[nx + ny + iz]];
    const RankInfo &r = ri[q];
    return (size_t)nmine * r.off + (size_t)k * (size_t)r.cnt +
           ((size_t)(ix - r.xo) * (size_t)r.dy + (size_t)(iy - r.yo)) * (size_t)r.dz + (size_t)(iz - r.zo);
}

// Received pieces -> whole orbitals. blockIdx.y selects the orbital.
__global__ void xfer_unpack(const double *__restrict__ in, double *__restrict__ out, int nmine,
                            int nx, int ny, int nz, const int *__restrict__ slab, const int *__restrict__ rank_of,
                            int npy, int npz, const RankInfo *__restrict__ ri)
{
    int ngrid = nx * ny * nz;
    int k = blockIdx.y;
    for(int g = blockIdx.x * blockDim.x + threadIdx.x; g < ngrid; g += gridDim.x * blockDim.x)
        out[(size_t)k * ngrid + g] = in[xfer_index(g, k, nmine, nx, ny, nz, slab, rank_of, npy, npz, ri)];
}

// Whole orbitals -> pieces to send.
__global__ void xfer_pack(const double *__restrict__ in, double *__restrict__ out, int nmine,
                          int nx, int ny, int nz, const int *__restrict__ slab, const int *__restrict__ rank_of,
                          int npy, int npz, const RankInfo *__restrict__ ri)
{
    int ngrid = nx * ny * nz;
    int k = blockIdx.y;
    for(int g = blockIdx.x * blockDim.x + threadIdx.x; g < ngrid; g += gridDim.x * blockDim.x)
        out[xfer_index(g, k, nmine, nx, ny, nz, slab, rank_of, npy, npz, ri)] = in[(size_t)k * ngrid + g];
}

}  // anonymous namespace

// ---------------------------------------------------------------------------------------------
// ExxGpuRing
// ---------------------------------------------------------------------------------------------

namespace {
int env_int(const char *name)
{
    const char *s = std::getenv(name);
    if(!s) return 0;
    int v = std::atoi(s);
    return (v > 0) ? v : 0;
}

// The two device buffers that the ring hands to MPI. With GPU aware MPI, intra node transfers
// go through IPC mappings that MPI caches by address; freeing these buffers after every Vexx
// call and allocating new ones can leave stale cached mappings. They are therefore kept for the
// life of the program and only replaced when a larger size is needed (new ones are allocated
// before the old ones are freed, so a new buffer never reuses the address of an old one).
struct RingPool
{
    double *buf[4] = {nullptr, nullptr, nullptr, nullptr};   // two chunk buffers, two accumulator buffers
    size_t bytes = 0;
    // The same for single precision transfers (ring_float_transfers): MPI sees these instead.
    float *fbuf[4] = {nullptr, nullptr, nullptr, nullptr};
    size_t fbytes = 0;
};
RingPool &ring_pool(void)
{
    static RingPool pool;
    return pool;
}

// MPI on pinned host buffers instead of device buffers: always without GPU aware MPI, and on
// request (RMG_EXX_RING_HOST_MPI=1) with it.
bool ring_host_staging(void);

// Chunks and accumulators travel around the ring in single precision when the exchange FFTs run
// in single precision (the pair products already carry float rounding then), with GPU aware MPI.
// Each chunk is rounded once, by its owner, and forwarded unchanged; an accumulator is rounded
// each time a rank adds to it. RMG_EXX_RING_FLOAT=0 keeps double transfers; =1 uses float
// transfers with double FFTs too (for testing their effect on accuracy).
static bool ring_float_transfers(bool single_precision)
{
    if(ring_host_staging()) return false;
    const char *e = std::getenv("RMG_EXX_RING_FLOAT");
    if(e && *e) return std::atoi(e) != 0;
    return single_precision;
}

bool ring_host_staging(void)
{
#if GPU_AWARE_MPI
    return env_int("RMG_EXX_RING_HOST_MPI") > 0;
#else
    return true;
#endif
}
}

int ExxGpuRing::DefaultMaxBatch(void)
{
    int b = env_int("RMG_EXX_GPU_BATCH");
    return b ? b : 32;
}

void ExxGpuRing::DeviceMemory(size_t &free_bytes, size_t &total_bytes)
{
    free_bytes = total_bytes = 0;
    rmg::error(gpuMemGetInfo(&free_bytes, &total_bytes));
}

bool ExxGpuRing::Enabled(void)
{
    const char *s = std::getenv("RMG_EXX_GPU");
    if(s && std::strcmp(s, "0") == 0) return false;
    return true;
}

bool ExxGpuRing::ChooseSizes(int nx, int ny, int nz, bool single_precision, int max_batch,
                             int rows_needed, int occ_needed, int &T, int &C)
{
    rows_needed = std::max(rows_needed, 1);
    occ_needed = std::max(occ_needed, 1);
    size_t npts = (size_t)nx * (size_t)ny * (size_t)nz;
    size_t ob = npts * sizeof(double);
    size_t slot = (size_t)nx * (size_t)ny * (size_t)(2 * (nz / 2 + 1)) * (single_precision ? sizeof(float) : sizeof(double));

    size_t freeb = 0, totalb = 0;
    if(gpuMemGetInfo(&freeb, &totalb) != gpuSuccess) return false;
    freeb += 4 * ring_pool().bytes + 4 * ring_pool().fbytes;   // held by the ring between calls, reusable
    size_t budget = freeb / 4 * 3;

    // Up to a quarter of the budget for batched transforms (buffer plus a work area of similar size).
    size_t bres = std::min<size_t>((size_t)std::max(max_batch, 1), std::max<size_t>((budget / 4) / (2 * slot), 1));
    size_t reserve = 2 * bres * slot;
    if(reserve >= budget) return false;
    // Orbitals that fit: 2 per row (orbital, accumulator), 5 per chunk slot (two chunk buffers, two
    // travelling accumulators and one local accumulator for the symmetric ring), plus 2 with single
    // precision transfers (four float buffers).
    long norb = (long)((budget - reserve) / ob);
    const long per_chunk = ring_float_transfers(single_precision) ? 7L : 5L;

    C = env_int("RMG_EXX_RING_CHUNK");
    T = env_int("RMG_EXX_ROW_TILE");
    if(!C) C = (int)std::min<long>({(long)occ_needed, 16L, std::max(1L, norb / 8)});
    if(!T) T = (int)std::min<long>((long)rows_needed, (norb - per_chunk * C) / 2);
    if(T < 1 && !env_int("RMG_EXX_RING_CHUNK"))
    {
        C = 1;
        T = (int)std::min<long>((long)rows_needed, (norb - per_chunk) / 2);
    }
    C = std::min(C, occ_needed);
    T = std::min(T, rows_needed);
    return (T >= 1 && C >= 1);
}

ExxGpuRing::ExxGpuRing(int nx_in, int ny_in, int nz_in,
                       const double *w_occ_host, int nocc_in,
                       const double *gfac_packed_dev,
                       bool single_precision, int max_batch, int max_rows, int max_chunk)
    : nx(nx_in), ny(ny_in), nz(nz_in), nocc(nocc_in), maxrows(max_rows), maxj(max_chunk),
      single(single_precision), d_gfac(gfac_packed_dev)
{
    size_t npts = (size_t)nx * (size_t)ny * (size_t)nz;
    if(npts > (size_t)INT_MAX) throw std::runtime_error("ExxGpuRing: grid too large for 32 bit indexing");
    if(nocc <= 0 || maxj <= 0 || maxrows <= 0) throw std::runtime_error("ExxGpuRing: empty tile or chunk");
    if((size_t)maxrows * (size_t)maxj > (size_t)INT_MAX) throw std::runtime_error("ExxGpuRing: too many pairs per step");

    nzc = nz / 2 + 1;
    ystride = 2 * nzc;
    pbasis = (int)npts;
    rdist = (size_t)nx * (size_t)ny * (size_t)ystride;
    cdist = (size_t)nx * (size_t)ny * (size_t)nzc;
    size_t ob = npts * sizeof(double);

    try
    {
#if SYCL_ENABLED
        // The descriptors are kept for the whole run (see get_plans) and stay committed to this queue.
        stream = gpu_sycl::persistent_queue(0);
#else
        gpuStreamCreateWithFlags(&stream, gpuStreamNonBlocking);
#endif
        rmg::error(gpuMalloc((void **)&d_outer, (size_t)maxrows * ob));
        rmg::error(gpuMalloc((void **)&d_acc, (size_t)maxrows * ob));
        rmg::error(gpuMalloc((void **)&d_w, nocc * sizeof(double)));
        gpuMemcpy(d_w, w_occ_host, nocc * sizeof(double), gpuMemcpyHostToDevice);
        host_staging = ring_host_staging();
        RingPool &pool = ring_pool();
        size_t need = (size_t)maxj * ob;
        if(pool.bytes < need)
        {
            double *nb[4] = {nullptr, nullptr, nullptr, nullptr};
            for(int k = 0; k < 4; k++)
                rmg::error(gpuMalloc((void **)&nb[k], need));
            for(int k = 0; k < 4; k++)
            {
                if(pool.buf[k]) gpuFree(pool.buf[k]);
                pool.buf[k] = nb[k];
            }
            pool.bytes = need;
        }
        for(int k = 0; k < 2; k++)
        {
            d_trav[k] = pool.buf[k];
            d_ain[k] = pool.buf[2 + k];
            if(host_staging)
            {
                gpuMallocHost((void **)&h_trav[k], need);
                gpuMallocHost((void **)&h_ain[k], need);
            }
        }
        rmg::error(gpuMalloc((void **)&d_aloc, need));
        xfer_float = ring_float_transfers(single);
        if(xfer_float)
        {
            // Pooled like the double buffers: MPI caches IPC mappings by address.
            size_t fneed = (size_t)maxj * npts * sizeof(float);
            if(pool.fbytes < fneed)
            {
                float *nb[4] = {nullptr, nullptr, nullptr, nullptr};
                for(int k = 0; k < 4; k++)
                    rmg::error(gpuMalloc((void **)&nb[k], fneed));
                for(int k = 0; k < 4; k++)
                {
                    if(pool.fbuf[k]) gpuFree(pool.fbuf[k]);
                    pool.fbuf[k] = nb[k];
                }
                pool.fbytes = fneed;
            }
            for(int k = 0; k < 2; k++)
            {
                d_travf[k] = pool.fbuf[k];
                d_ainf[k] = pool.fbuf[2 + k];
            }
        }

        // Half of the remaining free memory for the batch buffer plus the rocFFT work area.
        size_t slot = rdist * (single ? sizeof(float) : sizeof(double));
        size_t freeb = 0, totalb = 0;
        rmg::error(gpuMemGetInfo(&freeb, &totalb));
        size_t by_mem = (freeb / 2) / (2 * slot);
        batch = (int)std::min<size_t>({(size_t)std::max(max_batch, 1), (size_t)maxrows * (size_t)maxj, by_mem});
        if(batch < 1) throw std::runtime_error("ExxGpuRing: not enough device memory for one transform");
        rmg::error(gpuMalloc(&d_work, (size_t)batch * slot));
#if HIP_ENABLED
        fft_check(rocfft_execution_info_create(&info), "rocfft_execution_info_create");
        fft_check(rocfft_execution_info_set_stream(info, stream), "rocfft_execution_info_set_stream");
#endif
        get_plans(batch);
    }
    catch(...)
    {
        release();
        throw;
    }
}

bool ExxGpuRing::SetLayout(const std::vector<int> &dimsx, const std::vector<int> &dimsy, const std::vector<int> &dimsz,
                           const std::vector<int> &xoffsets, const std::vector<int> &yoffsets, const std::vector<int> &zoffsets,
                           const std::vector<int> &recvcounts, const std::vector<size_t> &recvoffsets)
{
    int npes = (int)dimsx.size();
    // Slab starts along each axis.
    auto starts = [](const std::vector<int> &off) {
        std::vector<int> v(off);
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        return v;
    };
    std::vector<int> sx = starts(xoffsets), sy = starts(yoffsets), sz = starts(zoffsets);
    int npx = (int)sx.size(), npy_ = (int)sy.size(), npz_ = (int)sz.size();
    if((long)npx * npy_ * npz_ != (long)npes) return false;

    auto slab_of = [](const std::vector<int> &st, int n, std::vector<int> &out) {
        for(int i = 0; i < n; i++)
            out.push_back((int)(std::upper_bound(st.begin(), st.end(), i) - st.begin()) - 1);
    };
    std::vector<int> slab;
    slab.reserve((size_t)nx + ny + nz);
    slab_of(sx, nx, slab);
    slab_of(sy, ny, slab);
    slab_of(sz, nz, slab);

    std::vector<int> rank_of(npes, -1);
    std::vector<RankInfo> ri(npes);
    size_t total = 0;
    for(int q = 0; q < npes; q++)
    {
        int a = (int)(std::lower_bound(sx.begin(), sx.end(), xoffsets[q]) - sx.begin());
        int b = (int)(std::lower_bound(sy.begin(), sy.end(), yoffsets[q]) - sy.begin());
        int c = (int)(std::lower_bound(sz.begin(), sz.end(), zoffsets[q]) - sz.begin());
        int cell = (a * npy_ + b) * npz_ + c;
        if(rank_of[cell] != -1) return false;
        rank_of[cell] = q;
        // Each subdomain must exactly fill its slab cell.
        int ex = ((a + 1 < npx) ? sx[a + 1] : nx) - sx[a];
        int ey = ((b + 1 < npy_) ? sy[b + 1] : ny) - sy[b];
        int ez = ((c + 1 < npz_) ? sz[c + 1] : nz) - sz[c];
        if(dimsx[q] != ex || dimsy[q] != ey || dimsz[q] != ez) return false;
        if(recvcounts[q] != dimsx[q] * dimsy[q] * dimsz[q]) return false;
        ri[q] = RankInfo{dimsx[q], dimsy[q], dimsz[q], xoffsets[q], yoffsets[q], zoffsets[q], recvcounts[q], 0, recvoffsets[q]};
        total += (size_t)recvcounts[q];
    }
    if(total != (size_t)pbasis) return false;

    npy = npy_;
    npz = npz_;
    rmg::error(gpuMalloc((void **)&d_slab, slab.size() * sizeof(int)));
    gpuMemcpy(d_slab, slab.data(), slab.size() * sizeof(int), gpuMemcpyHostToDevice);
    rmg::error(gpuMalloc((void **)&d_rank_of, rank_of.size() * sizeof(int)));
    gpuMemcpy(d_rank_of, rank_of.data(), rank_of.size() * sizeof(int), gpuMemcpyHostToDevice);
    rmg::error(gpuMalloc(&d_rinfo, ri.size() * sizeof(RankInfo)));
    gpuMemcpy(d_rinfo, ri.data(), ri.size() * sizeof(RankInfo), gpuMemcpyHostToDevice);
    return true;
}

void ExxGpuRing::unpack(const double *pieces_host, double *d_stage, double *d_dest, int nmine)
{
    size_t bytes = (size_t)nmine * (size_t)pbasis * sizeof(double);
    gpuMemcpyAsync(d_stage, pieces_host, bytes, gpuMemcpyHostToDevice, stream);
    dim3 grid(grid_blocks(pbasis), nmine);
    GPU_LAUNCH((xfer_unpack), grid, THREADS, 0, stream, d_stage, d_dest, nmine, nx, ny, nz, d_slab, d_rank_of,
                                             npy, npz, (const RankInfo *)d_rinfo);
    rmg::error(gpuGetLastError());
    // The caller reuses pieces_host for the next sub step.
    gpuStreamSynchronize(stream);
}

void ExxGpuRing::LoadRowsSub(const double *pieces_host, int nmine, int u0)
{
    if(nmine <= 0) return;
    if(u0 + nmine > maxrows) throw std::runtime_error("ExxGpuRing: tile larger than max_rows");
    // The accumulators are free until ResetRows, so they serve as the staging area.
    size_t off = (size_t)u0 * (size_t)pbasis;
    unpack(pieces_host, d_acc + off, d_outer + off, nmine);
}

void ExxGpuRing::LoadChunkSub(const double *pieces_host, int nmine, int u0)
{
    if(nmine <= 0) return;
    if(u0 + nmine > maxj) throw std::runtime_error("ExxGpuRing: chunk larger than max_chunk");
    // d_trav[1] only receives data once the ring is running.
    size_t off = (size_t)u0 * (size_t)pbasis;
    unpack(pieces_host, d_trav[1] + off, d_trav[0] + off, nmine);
}

void ExxGpuRing::PackRowsSub(double *pieces_host, int nmine, int u0)
{
    if(nmine <= 0) return;
    if(u0 + nmine > ni) throw std::runtime_error("ExxGpuRing: packing rows beyond the tile");
    // The outer orbitals of the finished tile are no longer needed, so they serve as the staging area.
    size_t off = (size_t)u0 * (size_t)pbasis;
    dim3 grid(grid_blocks(pbasis), nmine);
    GPU_LAUNCH((xfer_pack), grid, THREADS, 0, stream, d_acc + off, d_outer + off, nmine, nx, ny, nz, d_slab, d_rank_of,
                                           npy, npz, (const RankInfo *)d_rinfo);
    rmg::error(gpuGetLastError());
    gpuMemcpyAsync(pieces_host, d_outer + off, (size_t)nmine * (size_t)pbasis * sizeof(double),
                             gpuMemcpyDeviceToHost, stream);
    gpuStreamSynchronize(stream);
}

void ExxGpuRing::LoadRowsFull(const double *rows_host, int n, int row0)
{
    if(n <= 0) return;
    if(row0 + n > maxrows) throw std::runtime_error("ExxGpuRing: tile larger than max_rows");
    gpuMemcpy(d_outer + (size_t)row0 * (size_t)pbasis, rows_host, (size_t)n * (size_t)pbasis * sizeof(double),
                        gpuMemcpyHostToDevice);
}

void ExxGpuRing::LoadChunkFromRows(int row0, int n)
{
    if(n <= 0) return;
    if(n > maxj) throw std::runtime_error("ExxGpuRing: chunk larger than max_chunk");
    if(row0 + n > maxrows) throw std::runtime_error("ExxGpuRing: chunk rows outside the tile");
    gpuMemcpyAsync(d_trav[0], d_outer + (size_t)row0 * (size_t)pbasis, (size_t)n * (size_t)pbasis * sizeof(double),
                             gpuMemcpyDeviceToDevice, stream);
    gpuStreamSynchronize(stream);
}

void ExxGpuRing::LoadChunkFull(const double *chunk_host, int n)
{
    if(n <= 0) return;
    if(n > maxj) throw std::runtime_error("ExxGpuRing: chunk larger than max_chunk");
    gpuMemcpy(d_trav[0], chunk_host, (size_t)n * (size_t)pbasis * sizeof(double), gpuMemcpyHostToDevice);
}

void ExxGpuRing::ResetRows(int n)
{
    if(n < 0 || n > maxrows) throw std::runtime_error("ExxGpuRing: tile larger than max_rows");
    ni = n;
    if(ni == 0) return;
    rmg::error(gpuMemsetAsync(d_acc, 0, (size_t)ni * (size_t)pbasis * sizeof(double), stream));
    gpuStreamSynchronize(stream);
}

ExxGpuRing::Plans &ExxGpuRing::get_plans(int nb)
{
    for(auto &e : plans) if(e.first == nb) return e.second;

    Plans pl;
#if SYCL_ENABLED
    // Committed descriptors are kept for the whole run: a new ExxGpuRing is made for every Vexx call
    // and committing compiles the DFT kernels. Callers pass sizes from gpu_sycl::dft_batch_count.
    static std::mutex m;
    // Never freed: destroying descriptors at exit, after the SYCL runtime, is not safe.
    static auto &cache = *new std::vector<std::tuple<int, int, int, int, bool, Plans>>;
    std::lock_guard<std::mutex> lock(m);
    for(auto &c : cache)
        if(std::get<0>(c) == nx && std::get<1>(c) == ny && std::get<2>(c) == nz && std::get<3>(c) == nb && std::get<4>(c) == single)
        {
            plans.emplace_back(nb, std::get<5>(c));
            return plans.back().second;
        }
    if(single)
        pl.fs = make_r2c_descriptor<oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::SINGLE,
                                    oneapi::mkl::dft::domain::REAL>>(nx, ny, nz, nb, *stream);
    else
        pl.fd = make_r2c_descriptor<oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::DOUBLE,
                                    oneapi::mkl::dft::domain::REAL>>(nx, ny, nz, nb, *stream);
    cache.emplace_back(nx, ny, nz, nb, single, pl);
    plans.emplace_back(nb, pl);
    return plans.back().second;
#else
    size_t ws = 0;
    create_r2c_plans(nx, ny, nz, single, nb, pl.f, pl.b, ws);
#if CUDA_ENABLED
    pl.made = true;
    fft_check(cufftSetStream(pl.f, stream), "cufftSetStream");
    fft_check(cufftSetStream(pl.b, stream), "cufftSetStream");
#endif
    plans.emplace_back(nb, pl);

    if(ws > fftwork_size)
    {
        // The work area may be in use by work already queued.
        gpuStreamSynchronize(stream);
        if(d_fftwork) gpuFree(d_fftwork);
        d_fftwork = nullptr;
        rmg::error(gpuMalloc(&d_fftwork, ws));
        fftwork_size = ws;
#if HIP_ENABLED
        fft_check(rocfft_execution_info_set_work_buffer(info, d_fftwork, fftwork_size),
                  "rocfft_execution_info_set_work_buffer");
#else
        // Every plan uses the (new) shared work area.
        for(auto &e : plans)
        {
            fft_check(cufftSetWorkArea(e.second.f, d_fftwork), "cufftSetWorkArea");
            fft_check(cufftSetWorkArea(e.second.b, d_fftwork), "cufftSetWorkArea");
        }
#endif
    }
#if CUDA_ENABLED
    else if(fftwork_size)
    {
        fft_check(cufftSetWorkArea(pl.f, d_fftwork), "cufftSetWorkArea");
        fft_check(cufftSetWorkArea(pl.b, d_fftwork), "cufftSetWorkArea");
    }
#endif
    return plans.back().second;
#endif
}

void ExxGpuRing::fft_forward(Plans &pl)
{
#if SYCL_ENABLED
    if(single) oneapi::mkl::dft::compute_forward(*pl.fs, (float *)d_work);
    else       oneapi::mkl::dft::compute_forward(*pl.fd, (double *)d_work);
#elif HIP_ENABLED
    void *bufs[1] = {d_work};
    fft_check(rocfft_execute(pl.f, bufs, nullptr, info), "forward execute");
#else
    if(single) fft_check(cufftExecR2C(pl.f, (cufftReal *)d_work, (cufftComplex *)d_work), "forward execute");
    else       fft_check(cufftExecD2Z(pl.f, (cufftDoubleReal *)d_work, (cufftDoubleComplex *)d_work), "forward execute");
#endif
}

void ExxGpuRing::fft_inverse(Plans &pl)
{
#if SYCL_ENABLED
    if(single) oneapi::mkl::dft::compute_backward(*pl.fs, (float *)d_work);
    else       oneapi::mkl::dft::compute_backward(*pl.fd, (double *)d_work);
#elif HIP_ENABLED
    void *bufs[1] = {d_work};
    fft_check(rocfft_execute(pl.b, bufs, nullptr, info), "inverse execute");
#else
    if(single) fft_check(cufftExecC2R(pl.b, (cufftComplex *)d_work, (cufftReal *)d_work), "inverse execute");
    else       fft_check(cufftExecZ2D(pl.b, (cufftDoubleComplex *)d_work, (cufftDoubleReal *)d_work), "inverse execute");
#endif
}

void ExxGpuRing::add_block(const double *d_jblock, int j0, int nbj, int i0, int nsym, const double *d_wrow, double *d_A)
{
    int total = (ni - i0) * nbj;
    const double *w = d_w + j0;
    int npacked = (int)cdist;
    for(int k0 = 0; k0 < total; k0 += batch)
    {
        int nb = std::min(batch, total - k0);
#if SYCL_ENABLED
        Plans &pl = get_plans(gpu_sycl::dft_batch_count(nb, batch));
#else
        Plans &pl = get_plans(nb);
#endif
        dim3 grid(grid_blocks(pbasis), nb);
        dim3 cgrid(grid_blocks(npacked), nb);
        dim3 agrid(grid_blocks(pbasis));

        if(single) GPU_LAUNCH((ring_pack<float>), grid, THREADS, 0, stream, d_outer, d_jblock, (float *)d_work, k0, nbj, i0, ny, nz, pbasis, ystride, rdist);
        else       GPU_LAUNCH((ring_pack<double>), grid, THREADS, 0, stream, d_outer, d_jblock, (double *)d_work, k0, nbj, i0, ny, nz, pbasis, ystride, rdist);

        fft_forward(pl);

        if(single) GPU_LAUNCH((exx_apply_gfac<float>), cgrid, THREADS, 0, stream, (float *)d_work, d_gfac, npacked, cdist);
        else       GPU_LAUNCH((exx_apply_gfac<double>), cgrid, THREADS, 0, stream, (double *)d_work, d_gfac, npacked, cdist);

        fft_inverse(pl);

        if(single) GPU_LAUNCH((ring_accumulate<float>), agrid, THREADS, 0, stream, (const float *)d_work, d_jblock, w, d_acc, k0, nb, nbj, i0,
                                                                         d_outer, d_wrow, nsym, d_A, ny, nz, pbasis, ystride, rdist);
        else       GPU_LAUNCH((ring_accumulate<double>), agrid, THREADS, 0, stream, (const double *)d_work, d_jblock, w, d_acc, k0, nb, nbj, i0,
                                                                          d_outer, d_wrow, nsym, d_A, ny, nz, pbasis, ystride, rdist);
    }
    rmg::error(gpuGetLastError());
}

// Ring timers (rank 0's view, summed over the ring steps of every exchange application):
//   compute      from the launch of a step's device work until the device has finished it
//                (with host staging this includes the host-to-device copy of the chunk)
//   chunk wait   time the chunk transfer ran on after the device finished: the part of the
//                chunk transfer that was not hidden behind the step's work
//   accumulator  symmetric ring only: adding this rank's contribution to the chunk's accumulator,
//                forwarding it and waiting for the next one, which also waits for the right
//                neighbour to finish its step
static const char *ring_timer_compute = "5-Functional: Exx ring: compute";
static const char *ring_timer_chunk = "5-Functional: Exx ring: chunk wait";
static const char *ring_timer_accum = "5-Functional: Exx ring: accumulator";

// Per-rank totals of the three ring timers for one ring pass, reported as min/avg/max over the
// ring's ranks at the end of the pass (ring_report). The ring moves at the pace of its slowest
// rank, so a large spread in compute with matching accumulator waits on the other ranks points
// at one slow device; an even spread points at the ring structure.
struct RingStats {
    double compute = 0.0, chunk = 0.0, accum = 0.0;
};
using ring_clock = std::chrono::steady_clock;
static double ring_seconds(ring_clock::time_point a, ring_clock::time_point b)
{
    return std::chrono::duration<double>(b - a).count();
}

// Waits for the step's device work and the chunk transfers, progressing MPI meanwhile, and
// splits the time between the compute and chunk-wait timers. RTc and t0 were started before the
// step's device work was launched.
static void ring_wait_step(gpuStream_t stream, int n, MPI_Request *reqs, RmgTimer *RTc,
                           ring_clock::time_point t0, RingStats &rs)
{
    bool gpu_done = false;
    int comm_done = (n == 0);
    RmgTimer *RTw = nullptr;
    ring_clock::time_point tg = t0;
    while(!gpu_done || !comm_done)
    {
        if(!comm_done) MPI_Testall(n, reqs, &comm_done, MPI_STATUSES_IGNORE);
        if(!gpu_done)
        {
            gpuError_t st = gpuStreamQuery(stream);
            if(st == gpuSuccess)
            {
                gpu_done = true;
                tg = ring_clock::now();
                delete RTc;
                RTc = nullptr;
                if(!comm_done) RTw = new RmgTimer(ring_timer_chunk);
            }
            else if(st != gpuErrorNotReady) rmg::error(st);
        }
    }
    delete RTc;
    delete RTw;
    rs.compute += ring_seconds(t0, tg);
    rs.chunk += ring_seconds(tg, ring_clock::now());
}

// One line per ring pass from the ring's rank 0: min / avg / max over the ring's ranks, and the
// ring rank with the most compute. The log file gets the ring containing world rank 0; every
// ring's line also goes to stdout. Only with RMG_EXX_RING_REPORT=1 (the reductions are collective,
// so the variable must be set the same way on all ranks, as it is for a job's environment); the
// ring timers are recorded either way.
static void ring_report(MPI_Comm comm, const char *kind, const RingStats &rs)
{
    static const bool report = [] {
        const char *e = std::getenv("RMG_EXX_RING_REPORT");
        return e && std::atoi(e) != 0;
    }();
    if(!report) return;
    int P = 1, r = 0, wr = 0;
    MPI_Comm_size(comm, &P);
    MPI_Comm_rank(comm, &r);
    MPI_Comm_rank(MPI_COMM_WORLD, &wr);
    double v[3] = {rs.compute, rs.chunk, rs.accum};
    double vmin[3], vmax[3], vsum[3];
    MPI_Reduce(v, vmin, 3, MPI_DOUBLE, MPI_MIN, 0, comm);
    MPI_Reduce(v, vmax, 3, MPI_DOUBLE, MPI_MAX, 0, comm);
    MPI_Reduce(v, vsum, 3, MPI_DOUBLE, MPI_SUM, 0, comm);
    struct { double val; int rank; } mine = {rs.compute, r}, slowest;
    MPI_Reduce(&mine, &slowest, 1, MPI_DOUBLE_INT, MPI_MAXLOC, 0, comm);
    if(r != 0) return;
    char line[512];
    std::snprintf(line, sizeof(line),
        "Exx ring (%s, %d ranks, world rank %d): compute %.2f/%.2f/%.2f  chunk wait %.2f/%.2f/%.2f  "
        "accumulator %.2f/%.2f/%.2f s (min/avg/max); most compute on ring rank %d\n",
        kind, P, wr, vmin[0], vsum[0] / P, vmax[0], vmin[1], vsum[1] / P, vmax[1],
        vmin[2], vsum[2] / P, vmax[2], slowest.rank);
    rmg::printlog("%s", line);
    if(wr != 0) { std::fputs(line, stdout); std::fflush(stdout); }
}

void ExxGpuRing::Run(MPI_Comm comm, const std::vector<int> &jstart, const std::vector<int> &jcount)
{
    int P = 1, r = 0;
    MPI_Comm_size(comm, &P);
    MPI_Comm_rank(comm, &r);
    const int left = (r - 1 + P) % P;
    const int right = (r + 1) % P;
    const int tag = 4711;
    size_t ob = (size_t)pbasis * sizeof(double);
    for(int c : jcount)
        if(c > maxj) throw std::runtime_error("ExxGpuRing: ring chunk larger than max_chunk");

    // One orbital is the unit of transfer so that counts stay small.
    MPI_Datatype orb;
    MPI_Type_contiguous(pbasis, xfer_float ? MPI_FLOAT : MPI_DOUBLE, &orb);
    MPI_Type_commit(&orb);

    // This rank's chunk was loaded into d_trav[0]. With host staging MPI needs it in h_trav[0];
    // with single precision transfers it travels as floats from d_travf.
    void *mbuf[2];
    for(int k = 0; k < 2; k++)
        mbuf[k] = host_staging ? (void *)h_trav[k] : (xfer_float ? (void *)d_travf[k] : (void *)d_trav[k]);
    if(host_staging && jcount[r] > 0)
        gpuMemcpy(h_trav[0], d_trav[0], (size_t)jcount[r] * ob, gpuMemcpyDeviceToHost);
    if(xfer_float && jcount[r] > 0)
    {
        size_t n = (size_t)jcount[r] * (size_t)pbasis;
        GPU_LAUNCH((vec_d2f), grid_blocks(n), THREADS, 0, stream, d_travf[0], d_trav[0], n);
        rmg::error(gpuGetLastError());
        gpuStreamSynchronize(stream);
    }

    RingStats rs;
    int cur = 0;
    for(int step = 0; step < P; step++)
    {
        int b = (r + step) % P;
        int nbj = jcount[b];
        MPI_Request reqs[2];
        int nreq = 0;

        // The block held now goes left, the next one arrives from the right.
        if(step < P - 1)
        {
            int bn = (r + step + 1) % P;
            if(jcount[bn] > 0) MPI_Irecv(mbuf[1 - cur], jcount[bn], orb, right, tag, comm, &reqs[nreq++]);
            if(nbj > 0) MPI_Isend(mbuf[cur], nbj, orb, left, tag, comm, &reqs[nreq++]);
        }

        RmgTimer *RTc = new RmgTimer(ring_timer_compute);
        ring_clock::time_point t0 = ring_clock::now();
        if(host_staging && nbj > 0)
            gpuMemcpyAsync(d_trav[cur], h_trav[cur], (size_t)nbj * ob, gpuMemcpyHostToDevice, stream);
        // A received chunk arrived as floats; the own chunk (step 0) is used in double as loaded.
        if(xfer_float && step > 0 && nbj > 0)
        {
            size_t n = (size_t)nbj * (size_t)pbasis;
            GPU_LAUNCH((vec_f2d), grid_blocks(n), THREADS, 0, stream, d_trav[cur], d_travf[cur], n);
            rmg::error(gpuGetLastError());
        }
        if(ni > 0 && nbj > 0) add_block(d_trav[cur], jstart[b], nbj, 0, 0, nullptr, nullptr);

        // Progress the transfers while the device works, then wait for both.
        ring_wait_step(stream, nreq, reqs, RTc, t0, rs);
        cur = 1 - cur;
    }
    ring_report(comm, xfer_float ? "plain, float transfers" : "plain", rs);

    MPI_Type_free(&orb);
}

// Symmetric ring. Every rank's tile holds its occupied rows first (rows 0 .. nocc_rows-1, global
// occupied states occ_row0 ...) and its unoccupied rows after them. The chunk travelling on each
// rank is a slice of that rank's occupied rows (rows chunk_row0 ...). The block pair of ranks
// (r, s) is seen twice: at step k = (s - r) mod P on rank r and at step P - k on rank s. Only one
// of them computes the occupied x occupied pairs: rank r if 2k < P, or if 2k == P and r < s.
// That rank adds w_j v_ij psi_j to its row i as usual and w_i v_ij psi_i to the chunk's
// accumulator, which travels with the chunk and is added to the owner's rows when it comes back.
// The other rank only computes its unoccupied rows against the chunk. Step 0 (the own chunk) is
// done in full without the accumulator.
void ExxGpuRing::RunSym(MPI_Comm comm, const std::vector<int> &jstart, const std::vector<int> &jcount,
                        int nocc_rows, int occ_row0, int chunk_row0)
{
    int P = 1, r = 0;
    MPI_Comm_size(comm, &P);
    MPI_Comm_rank(comm, &r);
    const int left = (r - 1 + P) % P;
    const int right = (r + 1) % P;
    const int tag = 4711, atag = 4712;
    size_t ob = (size_t)pbasis * sizeof(double);
    for(int c : jcount)
        if(c > maxj) throw std::runtime_error("ExxGpuRing: ring chunk larger than max_chunk");
    if(nocc_rows < 0 || nocc_rows > ni) throw std::runtime_error("ExxGpuRing: bad number of occupied rows");
    const double *d_wrow = d_w + occ_row0;

    MPI_Datatype orb;
    MPI_Type_contiguous(pbasis, xfer_float ? MPI_FLOAT : MPI_DOUBLE, &orb);
    MPI_Type_commit(&orb);

    // Transfer buffers: pinned host buffers with host staging, float device buffers with single
    // precision transfers (chunks rounded once by their owner and forwarded unchanged; an
    // accumulator converted to double, added to and rounded again only on ranks that add to it),
    // the double device buffers otherwise.
    void *mbuf[2], *abuf[2];
    for(int k = 0; k < 2; k++)
    {
        mbuf[k] = host_staging ? (void *)h_trav[k] : (xfer_float ? (void *)d_travf[k] : (void *)d_trav[k]);
        abuf[k] = host_staging ? (void *)h_ain[k] : (xfer_float ? (void *)d_ainf[k] : (void *)d_ain[k]);
    }
    if(host_staging && jcount[r] > 0)
        gpuMemcpy(h_trav[0], d_trav[0], (size_t)jcount[r] * ob, gpuMemcpyDeviceToHost);
    if(xfer_float && jcount[r] > 0)
    {
        size_t n = (size_t)jcount[r] * (size_t)pbasis;
        GPU_LAUNCH((vec_d2f), grid_blocks(n), THREADS, 0, stream, d_travf[0], d_trav[0], n);
        rmg::error(gpuGetLastError());
        gpuStreamSynchronize(stream);
    }
    // The accumulator of the own chunk starts at zero.
    if(jcount[r] > 0)
    {
        if(host_staging) std::memset(h_ain[0], 0, (size_t)jcount[r] * ob);
        else if(xfer_float) rmg::error(gpuMemset(d_ainf[0], 0, (size_t)jcount[r] * (size_t)pbasis * sizeof(float)));
        else rmg::error(gpuMemset(d_ain[0], 0, (size_t)jcount[r] * ob));
    }

    RingStats rs;
    int cur = 0;
    for(int step = 0; step < P; step++)
    {
        int b = (r + step) % P;
        int nbj = jcount[b];
        MPI_Request rp[2], ra[2];
        int np = 0, na = 0;

        // Chunk: the one held now goes left, the next one arrives from the right. The accumulator
        // of the next chunk arrives from the right once that rank has finished its step.
        if(step < P - 1)
        {
            int bn = (r + step + 1) % P;
            if(jcount[bn] > 0)
            {
                MPI_Irecv(mbuf[1 - cur], jcount[bn], orb, right, tag, comm, &rp[np++]);
                MPI_Irecv(abuf[1 - cur], jcount[bn], orb, right, atag, comm, &ra[na++]);
            }
            if(nbj > 0) MPI_Isend(mbuf[cur], nbj, orb, left, tag, comm, &rp[np++]);
        }
        else if(P > 1 && jcount[r] > 0)
        {
            // Last step: the own chunk's accumulator comes home from the right at the end of this
            // step. The receive must be posted now, before waiting for our own accumulator send
            // below, or every rank would wait on a send that nobody has posted a receive for.
            MPI_Irecv(abuf[1 - cur], jcount[r], orb, right, atag, comm, &ra[na++]);
        }

        bool sym = false;
        RmgTimer *RTc = new RmgTimer(ring_timer_compute);
        ring_clock::time_point t0 = ring_clock::now();
        if(nbj > 0)
        {
            if(host_staging)
                gpuMemcpyAsync(d_trav[cur], h_trav[cur], (size_t)nbj * ob, gpuMemcpyHostToDevice, stream);
            // A received chunk arrived as floats; the own chunk (step 0) is used in double as loaded.
            if(xfer_float && step > 0)
            {
                size_t n = (size_t)nbj * (size_t)pbasis;
                GPU_LAUNCH((vec_f2d), grid_blocks(n), THREADS, 0, stream, d_trav[cur], d_travf[cur], n);
                rmg::error(gpuGetLastError());
            }
            if(step == 0)
            {
                if(ni > 0) add_block(d_trav[cur], jstart[b], nbj, 0, 0, nullptr, nullptr);
            }
            else
            {
                sym = ((2 * step < P) || (2 * step == P && r < b)) && nocc_rows > 0;
                if(sym)
                {
                    rmg::error(gpuMemsetAsync(d_aloc, 0, (size_t)nbj * ob, stream));
                    add_block(d_trav[cur], jstart[b], nbj, 0, nocc_rows, d_wrow, d_aloc);
                }
                else if(ni > nocc_rows)
                {
                    add_block(d_trav[cur], jstart[b], nbj, nocc_rows, 0, nullptr, nullptr);
                }
            }
        }

        // This step's work and the chunk transfers. The incoming accumulator is not waited for here:
        // it is sent only after the right neighbour's step, and waiting for it before passing on our
        // own accumulator would make every rank wait on the next one around the ring.
        ring_wait_step(stream, np, rp, RTc, t0, rs);

        // Pass the held chunk's accumulator on, with this rank's contributions added. Its incoming
        // value arrived during the previous step (or is zero for the own chunk).
        RmgTimer *RTa = new RmgTimer(ring_timer_accum);
        ring_clock::time_point ta = ring_clock::now();
        if(nbj > 0 && P > 1)
        {
            if(sym)
            {
                size_t n = (size_t)nbj * (size_t)pbasis;
                if(host_staging)
                    gpuMemcpyAsync(d_ain[cur], h_ain[cur], n * sizeof(double), gpuMemcpyHostToDevice, stream);
                if(xfer_float)
                {
                    GPU_LAUNCH((vec_f2d), grid_blocks(n), THREADS, 0, stream, d_ain[cur], d_ainf[cur], n);
                    rmg::error(gpuGetLastError());
                }
                GPU_LAUNCH((vec_add), grid_blocks(n), THREADS, 0, stream, d_ain[cur], d_aloc, n);
                rmg::error(gpuGetLastError());
                if(host_staging)
                    gpuMemcpyAsync(h_ain[cur], d_ain[cur], n * sizeof(double), gpuMemcpyDeviceToHost, stream);
                if(xfer_float)
                {
                    GPU_LAUNCH((vec_d2f), grid_blocks(n), THREADS, 0, stream, d_ainf[cur], d_ain[cur], n);
                    rmg::error(gpuGetLastError());
                }
                gpuStreamSynchronize(stream);
            }
            MPI_Isend(abuf[cur], nbj, orb, left, atag, comm, &ra[na++]);
        }
        MPI_Waitall(na, ra, MPI_STATUSES_IGNORE);
        delete RTa;
        rs.accum += ring_seconds(ta, ring_clock::now());
        cur = 1 - cur;
    }
    ring_report(comm, xfer_float ? "symmetric, float transfers" : "symmetric", rs);

    // The own chunk's accumulator came back from the right (sent at its last step) and is added
    // to the rows the chunk was taken from. With one rank nothing travelled and there is nothing to add.
    if(jcount[r] > 0 && P > 1)
    {
        size_t n = (size_t)jcount[r] * (size_t)pbasis;
        // Received during the last step into abuf[cur] (the buffer index has flipped since).
        if(host_staging)
            gpuMemcpyAsync(d_ain[cur], h_ain[cur], n * sizeof(double), gpuMemcpyHostToDevice, stream);
        if(xfer_float)
        {
            GPU_LAUNCH((vec_f2d), grid_blocks(n), THREADS, 0, stream, d_ain[cur], d_ainf[cur], n);
            rmg::error(gpuGetLastError());
        }
        GPU_LAUNCH((vec_add), grid_blocks(n), THREADS, 0, stream, d_acc + (size_t)chunk_row0 * (size_t)pbasis, d_ain[cur], n);
        rmg::error(gpuGetLastError());
        gpuStreamSynchronize(stream);
    }

    MPI_Type_free(&orb);
}

void ExxGpuRing::GetRows(double *rows_host)
{
    if(ni <= 0) return;
    gpuMemcpy(rows_host, d_acc, (size_t)ni * (size_t)pbasis * sizeof(double), gpuMemcpyDeviceToHost);
}

ExxGpuRing::~ExxGpuRing(void)
{
    release();
}

void ExxGpuRing::release(void)
{
    if(stream) gpuStreamSynchronize(stream);
    for(auto &e : plans)
    {
#if SYCL_ENABLED
        e.second.fs.reset();
        e.second.fd.reset();
#elif HIP_ENABLED
        if(e.second.f) rocfft_plan_destroy(e.second.f);
        if(e.second.b) rocfft_plan_destroy(e.second.b);
#else
        if(e.second.made)
        {
            cufftDestroy(e.second.f);
            cufftDestroy(e.second.b);
        }
#endif
    }
    plans.clear();
#if HIP_ENABLED
    if(info) rocfft_execution_info_destroy(info);
    info = nullptr;
#endif
    if(d_fftwork) gpuFree(d_fftwork);
    if(d_work) gpuFree(d_work);
    for(int k = 0; k < 2; k++)
    {
        // d_trav and d_ain belong to the ring pool and are kept for the next call.
        if(h_trav[k]) gpuFreeHost(h_trav[k]);
        if(h_ain[k]) gpuFreeHost(h_ain[k]);
        d_trav[k] = h_trav[k] = d_ain[k] = h_ain[k] = nullptr;
    }
    if(d_w) gpuFree(d_w);
    if(d_acc) gpuFree(d_acc);
    if(d_outer) gpuFree(d_outer);
    if(d_aloc) gpuFree(d_aloc);
    d_aloc = nullptr;
    for(int k = 0; k < 2; k++)
        d_travf[k] = d_ainf[k] = nullptr;   // owned by the ring pool
    if(d_slab) gpuFree(d_slab);
    if(d_rank_of) gpuFree(d_rank_of);
    if(d_rinfo) gpuFree(d_rinfo);
    d_slab = d_rank_of = nullptr;
    d_rinfo = nullptr;
    d_fftwork = d_work = nullptr;
    d_w = d_acc = d_outer = nullptr;
    fftwork_size = 0;
#if SYCL_ENABLED
    if(stream) stream->wait();   // the persistent queue is not destroyed
#else
    if(stream) rmg::error(gpuStreamDestroy(stream));
#endif
    stream = nullptr;
}

#endif
