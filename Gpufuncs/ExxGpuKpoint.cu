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

// k-point exact exchange rows on the GPU. One source for both backends, as ExxGpuGamma.hip.cpp:
// device memory, copies and streams use RMG's gpu* wrappers (GpuAlloc.h) and names (rmgtypedefs.h),
// the FFTs rocFFT or cuFFT. GpuAlloc.h must come before rmgtypedefs.h (see ExxGpuGamma.hip.cpp).
#include <algorithm>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <cstdio>
#include <stdexcept>
#include <string>
#include "ExxGpuKpoint.h"
#include "GpuAlloc.h"
#include "rmgtypedefs.h"
#include "rmg_error.h"
#include "gpu_launch.h"
#if SYCL_ENABLED
#include <mutex>
#include <tuple>
#include <vector>
#endif

namespace {

#if SYCL_ENABLED
#elif HIP_ENABLED
void fftk_check(rocfft_status st, const char *what)
{
    if(st != rocfft_status_success)
        throw std::runtime_error(std::string("ExxGpuKpoint: ") + what + " failed, rocfft status " + std::to_string((int)st));
}
#else
void fftk_check(cufftResult st, const char *what)
{
    if(st != CUFFT_SUCCESS)
        throw std::runtime_error(std::string("ExxGpuKpoint: ") + what + " failed, cufft status " + std::to_string((int)st));
}
#endif

constexpr int KTHREADS = 256;

inline int kgrid_blocks(size_t n)
{
    size_t nb = (n + KTHREADS - 1) / KTHREADS;
    return (int)std::min(nb, (size_t)65535);
}

// Complex numbers are stored interleaved (re, im) as in std::complex. R is the transform precision.

// Pair densities of the batch: out[b][r] = sum_c psi_i[c][r] * conj(psi_j[c][r]), j = j0 + b
// (blockIdx.y = b). Same convention as exx_pair_density in Exxbase.cpp.
template <typename R>
__global__ void kp_pair(const double *__restrict__ psii, const double *__restrict__ psiq,
                        R *__restrict__ out, int j0, int ncomp, size_t npts)
{
    const int b = blockIdx.y;
    const double *pj = psiq + 2 * (size_t)(j0 + b) * (size_t)ncomp * npts;
    R *o = out + 2 * (size_t)b * npts;
    for(size_t r = (size_t)blockIdx.x * blockDim.x + threadIdx.x; r < npts; r += (size_t)gridDim.x * blockDim.x)
    {
        double sr = 0.0, si = 0.0;
        for(int c = 0; c < ncomp; c++)
        {
            size_t p = 2 * ((size_t)c * npts + r);
            double ar = psii[p], ai = psii[p+1];
            double br = pj[p],   bi = pj[p+1];
            // a * conj(b)
            sr += ar * br + ai * bi;
            si += ai * br - ar * bi;
        }
        o[2*r]   = (R)sr;
        o[2*r+1] = (R)si;
    }
}

// Multiply every transform of the batch by the real kernel gfac (blockIdx.y = b).
template <typename R>
__global__ void kp_gfac(R *__restrict__ data, const double *__restrict__ gfac, size_t npts)
{
    R *d = data + 2 * (size_t)blockIdx.y * npts;
    for(size_t g = (size_t)blockIdx.x * blockDim.x + threadIdx.x; g < npts; g += (size_t)gridDim.x * blockDim.x)
    {
        double f = gfac[g];
        d[2*g]   = (R)((double)d[2*g] * f);
        d[2*g+1] = (R)((double)d[2*g+1] * f);
    }
}

// acc[c][r] += sum_b w[j0+b] * v_b[r] * psi_j[c][r], j = j0 + b, summed in a fixed order.
template <typename R>
__global__ void kp_accumulate(const R *__restrict__ data, const double *__restrict__ psiq,
                              const double *__restrict__ w, double *__restrict__ acc,
                              int j0, int nb, int ncomp, size_t npts)
{
    for(size_t r = (size_t)blockIdx.x * blockDim.x + threadIdx.x; r < npts; r += (size_t)gridDim.x * blockDim.x)
    {
        for(int c = 0; c < ncomp; c++)
        {
            double sr = 0.0, si = 0.0;
            for(int b = 0; b < nb; b++)
            {
                const int j = j0 + b;
                double vr = (double)data[2 * ((size_t)b * npts + r)];
                double vi = (double)data[2 * ((size_t)b * npts + r) + 1];
                size_t p = 2 * (((size_t)j * (size_t)ncomp + (size_t)c) * npts + r);
                double pr = psiq[p], pi = psiq[p+1];
                double wj = w[j];
                // w * v * psi_j
                sr += wj * (vr * pr - vi * pi);
                si += wj * (vr * pi + vi * pr);
            }
            size_t q = 2 * ((size_t)c * npts + r);
            acc[q]   += sr;
            acc[q+1] += si;
        }
    }
}

// Row-group variants, used when the q block is smaller than the batch (distributed q blocks: every rank
// holds a few q orbitals and works on all rows). Transform b of the batch is pair (row r0 + b / nj,
// orbital j = b % nj); psii_all holds every row's outer orbital.
template <typename R>
__global__ void kp_pair_rows(const double *__restrict__ psii_all, const double *__restrict__ psiq,
                             R *__restrict__ out, int r0, int nj, int ncomp, size_t npts)
{
    const int b = blockIdx.y;
    const int row = r0 + b / nj;
    const int j = b % nj;
    const double *pi = psii_all + 2 * (size_t)row * (size_t)ncomp * npts;
    const double *pj = psiq + 2 * (size_t)j * (size_t)ncomp * npts;
    R *o = out + 2 * (size_t)b * npts;
    for(size_t r = (size_t)blockIdx.x * blockDim.x + threadIdx.x; r < npts; r += (size_t)gridDim.x * blockDim.x)
    {
        double sr = 0.0, si = 0.0;
        for(int c = 0; c < ncomp; c++)
        {
            size_t p = 2 * ((size_t)c * npts + r);
            double ar = pi[p], ai = pi[p+1];
            double br = pj[p], bi = pj[p+1];
            sr += ar * br + ai * bi;
            si += ai * br - ar * bi;
        }
        o[2*r]   = (R)sr;
        o[2*r+1] = (R)si;
    }
}

// acc[r0 + y][c][r] += sum_j w[j] * v_(y*nj + j)[r] * psi_j[c][r] for the rows of the group (blockIdx.y = y).
template <typename R>
__global__ void kp_accumulate_rows(const R *__restrict__ data, const double *__restrict__ psiq,
                                   const double *__restrict__ w, double *__restrict__ acc_all,
                                   int r0, int nj, int ncomp, size_t npts)
{
    const int y = blockIdx.y;
    double *acc = acc_all + 2 * (size_t)(r0 + y) * (size_t)ncomp * npts;
    for(size_t r = (size_t)blockIdx.x * blockDim.x + threadIdx.x; r < npts; r += (size_t)gridDim.x * blockDim.x)
    {
        for(int c = 0; c < ncomp; c++)
        {
            double sr = 0.0, si = 0.0;
            for(int j = 0; j < nj; j++)
            {
                size_t d = 2 * ((size_t)(y * nj + j) * npts + r);
                double vr = (double)data[d], vi = (double)data[d+1];
                size_t p = 2 * (((size_t)j * (size_t)ncomp + (size_t)c) * npts + r);
                double pr = psiq[p], pi = psiq[p+1];
                double wj = w[j];
                sr += wj * (vr * pr - vi * pi);
                si += wj * (vr * pi + vi * pr);
            }
            size_t q = 2 * ((size_t)c * npts + r);
            acc[q]   += sr;
            acc[q+1] += si;
        }
    }
}

#if SYCL_ENABLED
// Batched in-place complex transforms on an nx*ny*nz grid (z fastest, as the orbitals), unnormalised in
// both directions as the cuFFT and rocFFT plans. oneMKL keeps its own work area.
template <typename D> std::shared_ptr<D> make_c2c_descriptor(int nx, int ny, int nz, int nb, sycl::queue &q)
{
    auto d = std::make_shared<D>(std::vector<std::int64_t>{nx, ny, nz});
    std::int64_t dist = (std::int64_t)nx * ny * nz;
    d->set_value(oneapi::mkl::dft::config_param::NUMBER_OF_TRANSFORMS, (std::int64_t)nb);
    d->set_value(oneapi::mkl::dft::config_param::FWD_DISTANCE, dist);
    d->set_value(oneapi::mkl::dft::config_param::BWD_DISTANCE, dist);
    // In place: the default placement.
    d->commit(q);
    return d;
}
#elif HIP_ENABLED
// Batched in-place complex transforms on an nx*ny*nz grid (z fastest, as the orbitals).
void create_c2c_plans(int nx, int ny, int nz, bool single, int nb,
                      rocfft_plan &f, rocfft_plan &b, size_t &work_size)
{
    size_t lengths[3] = {(size_t)nz, (size_t)ny, (size_t)nx};
    rocfft_precision prec = single ? rocfft_precision_single : rocfft_precision_double;
    fftk_check(rocfft_plan_create(&f, rocfft_placement_inplace, rocfft_transform_type_complex_forward,
                                  prec, 3, lengths, (size_t)nb, nullptr), "forward plan");
    fftk_check(rocfft_plan_create(&b, rocfft_placement_inplace, rocfft_transform_type_complex_inverse,
                                  prec, 3, lengths, (size_t)nb, nullptr), "inverse plan");
    size_t ws = 0;
    fftk_check(rocfft_plan_get_work_buffer_size(f, &ws), "work buffer size");
    work_size = std::max(work_size, ws);
    fftk_check(rocfft_plan_get_work_buffer_size(b, &ws), "work buffer size");
    work_size = std::max(work_size, ws);
}
#else
void create_c2c_plans(int nx, int ny, int nz, bool single, int nb,
                      cufftHandle &f, cufftHandle &b, size_t &work_size)
{
    long long n[3] = {nx, ny, nz};
    long long dist = (long long)nx * ny * nz;
    size_t ws = 0;
    fftk_check(cufftCreate(&f), "cufftCreate");
    fftk_check(cufftSetAutoAllocation(f, 0), "cufftSetAutoAllocation");
    fftk_check(cufftMakePlanMany64(f, 3, n, nullptr, 1, dist, nullptr, 1, dist,
                                   single ? CUFFT_C2C : CUFFT_Z2Z, nb, &ws), "forward plan");
    work_size = std::max(work_size, ws);
    // cuFFT uses one plan for both directions; a second handle keeps the structure of the HIP path.
    fftk_check(cufftCreate(&b), "cufftCreate");
    fftk_check(cufftSetAutoAllocation(b, 0), "cufftSetAutoAllocation");
    fftk_check(cufftMakePlanMany64(b, 3, n, nullptr, 1, dist, nullptr, 1, dist,
                                   single ? CUFFT_C2C : CUFFT_Z2Z, nb, &ws), "inverse plan");
    work_size = std::max(work_size, ws);
}
#endif

// RMG_EXX_GPU_DEBUG=1: timings of plan setup, q upload and the first rows on stdout (every rank).
inline bool kp_debug(void)
{
    static int d = -1;
    if(d < 0) { const char *e = std::getenv("RMG_EXX_GPU_DEBUG"); d = (e && std::atoi(e)) ? 1 : 0; }
    return d == 1;
}
inline double kp_now(void)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

size_t transform_bytes(size_t npts, bool single)
{
    return npts * 2 * (single ? sizeof(float) : sizeof(double));
}

bool smooth_2357(int n)
{
    if(n < 1) return false;
    for(int p : {2, 3, 5, 7}) while(n % p == 0) n /= p;
    return n == 1;
}

} // namespace

bool ExxGpuKpoint::Enabled(void)
{
    const char *e = std::getenv("RMG_EXX_KPOINT_GPU");
    return !(e && std::atoi(e) == 0);
}

bool ExxGpuKpoint::Overlap(void)
{
    const char *e = std::getenv("RMG_EXX_GPU_OVERLAP");
    return e && std::atoi(e) != 0;
}

int ExxGpuKpoint::DefaultMaxBatch(void)
{
    const char *e = std::getenv("RMG_EXX_GPU_BATCH");
    int b = e ? std::atoi(e) : 32;
    return std::max(b, 1);
}

bool ExxGpuKpoint::Fits(int nx, int ny, int nz, int ncomp, int max_occ, int max_rows, bool single_precision)
{
    size_t npts = (size_t)nx * (size_t)ny * (size_t)nz;
    size_t orb = 2 * (size_t)ncomp * npts * sizeof(double);
    // q orbitals, rows and their accumulators, one transform and a work area of about one transform.
    size_t need = (size_t)max_occ * orb + 2 * (size_t)std::max(max_rows, 1) * orb + 2 * transform_bytes(npts, single_precision)
                  + npts * sizeof(double);
    size_t freeb = 0, totalb = 0;
    if(gpuMemGetInfo(&freeb, &totalb) != 0) return false;
    return need < (freeb / 4) * 3;
}

ExxGpuKpoint::ExxGpuKpoint(int nx_in, int ny_in, int nz_in, int ncomp_in, int max_occ, int max_rows,
                           bool single_precision, int max_batch)
    : nx(nx_in), ny(ny_in), nz(nz_in), ncomp(ncomp_in), maxocc(max_occ), maxrows(std::max(max_rows, 1)),
      single(single_precision)
{
    npts = (size_t)nx * (size_t)ny * (size_t)nz;
    if(npts > (size_t)INT_MAX) throw std::runtime_error("ExxGpuKpoint: grid too large for 32 bit FFT lengths");
    if(maxocc <= 0 || ncomp <= 0) throw std::runtime_error("ExxGpuKpoint: no occupied orbitals");
    size_t orb = 2 * (size_t)ncomp * npts * sizeof(double);

#if HIP_ENABLED || SYCL_ENABLED
    batched = smooth_2357(nx) && smooth_2357(ny) && smooth_2357(nz);
#else
    batched = true;
#endif
    if(const char *e = std::getenv("RMG_EXX_GPU_FFT_BATCHED")) batched = (std::atoi(e) != 0);

    try
    {
#if SYCL_ENABLED
        // The descriptors are kept for the whole run (see get_plans) and stay committed to this queue.
        stream = gpu_sycl::persistent_queue(1);
#else
        gpuStreamCreateWithFlags(&stream, gpuStreamNonBlocking);
#endif
        rmg::error(gpuMalloc((void **)&d_psiq, (size_t)maxocc * orb));
        rmg::error(gpuMalloc((void **)&d_psii, (size_t)maxrows * orb));
        rmg::error(gpuMalloc((void **)&d_acc, (size_t)maxrows * orb));
        rmg::error(gpuMalloc((void **)&d_w, (size_t)maxocc * sizeof(double)));
        rmg::error(gpuMalloc((void **)&d_gfac, npts * sizeof(double)));
        gpuMallocHost((void **)&h_stage, orb);

        // Half of the remaining free memory for the batch plus the FFT work area.
        size_t slot = transform_bytes(npts, single);
        size_t freeb = 0, totalb = 0;
        rmg::error(gpuMemGetInfo(&freeb, &totalb));
        size_t by_mem = (freeb / 2) / (2 * slot);
        // A batch holds pairs of one row or, for small q blocks, of several rows (rows_grouped).
        batch = (int)std::min<size_t>({(size_t)std::max(max_batch, 1), (size_t)maxocc * (size_t)maxrows, by_mem});
        if(batch < 1) throw std::runtime_error("ExxGpuKpoint: not enough device memory for one transform");
        rmg::error(gpuMalloc(&d_work, (size_t)batch * slot));
#if HIP_ENABLED
        fftk_check(rocfft_execution_info_create(&info), "rocfft_execution_info_create");
        fftk_check(rocfft_execution_info_set_stream(info, stream), "rocfft_execution_info_set_stream");
#endif
        double t0 = kp_now();
        if(kp_debug()) { std::printf("ExxGpuKpoint: grid %d %d %d ncomp %d occ %d rows %d batch %d batched fft %d single %d, creating plans\n",
                                     nx, ny, nz, ncomp, maxocc, maxrows, batch, (int)batched, (int)single); std::fflush(stdout); }
        get_plans(batch);
        if(kp_debug()) { std::printf("ExxGpuKpoint: plans ready in %.2f s, fft work %zu bytes\n", kp_now() - t0, fftwork_size);
                         std::fflush(stdout); }
    }
    catch(...)
    {
        release();
        throw;
    }
}

ExxGpuKpoint::~ExxGpuKpoint(void)
{
    release();
}

void ExxGpuKpoint::release(void)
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
    if(d_w) gpuFree(d_w);
    if(d_gfac) gpuFree(d_gfac);
    d_gfac = nullptr;
    if(d_acc) gpuFree(d_acc);
    if(d_psii) gpuFree(d_psii);
    if(d_psiq) gpuFree(d_psiq);
    if(h_stage) gpuFreeHost(h_stage);
    d_fftwork = d_work = nullptr;
    d_w = d_acc = d_psii = d_psiq = nullptr;
    h_stage = nullptr;
    fftwork_size = 0;
#if SYCL_ENABLED
    if(stream) stream->wait();   // the persistent queue is not destroyed
#else
    if(stream) rmg::error(gpuStreamDestroy(stream));
#endif
    stream = nullptr;
}

// Plans for nb transforms at once; with one-transform plans (batched == false) every batch size uses
// the same plan, executed nb times.
ExxGpuKpoint::Plans &ExxGpuKpoint::get_plans(int nb)
{
#if SYCL_ENABLED
    // A few descriptor sizes only (committing compiles the DFT kernels); a partial batch runs extra
    // transforms on unused slots of d_work, which holds batch transforms.
    int key = batched ? gpu_sycl::dft_batch_count(nb, batch) : 1;
#else
    int key = batched ? nb : 1;
#endif
    for(auto &e : plans) if(e.first == key) return e.second;

    Plans pl;
#if SYCL_ENABLED
    // Committed descriptors are kept for the whole run: a new ExxGpuKpoint is made for every Vexx call.
    // Never freed: destroying descriptors at exit, after the SYCL runtime, is not safe.
    static std::mutex m;
    static auto &cache = *new std::vector<std::tuple<int, int, int, int, bool, Plans>>;
    std::lock_guard<std::mutex> lock(m);
    for(auto &c : cache)
        if(std::get<0>(c) == nx && std::get<1>(c) == ny && std::get<2>(c) == nz && std::get<3>(c) == key && std::get<4>(c) == single)
        {
            plans.emplace_back(key, std::get<5>(c));
            return plans.back().second;
        }
    if(single)
        pl.fs = make_c2c_descriptor<oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::SINGLE,
                                    oneapi::mkl::dft::domain::COMPLEX>>(nx, ny, nz, key, *stream);
    else
        pl.fd = make_c2c_descriptor<oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::DOUBLE,
                                    oneapi::mkl::dft::domain::COMPLEX>>(nx, ny, nz, key, *stream);
    cache.emplace_back(nx, ny, nz, key, single, pl);
    plans.emplace_back(key, pl);
    return plans.back().second;
#else
    size_t ws = 0;
    create_c2c_plans(nx, ny, nz, single, key, pl.f, pl.b, ws);
#if CUDA_ENABLED
    pl.made = true;
    fftk_check(cufftSetStream(pl.f, stream), "cufftSetStream");
    fftk_check(cufftSetStream(pl.b, stream), "cufftSetStream");
#endif
    plans.emplace_back(key, pl);

    if(ws > fftwork_size)
    {
        gpuStreamSynchronize(stream);
        if(d_fftwork) gpuFree(d_fftwork);
        d_fftwork = nullptr;
        rmg::error(gpuMalloc(&d_fftwork, ws));
        fftwork_size = ws;
#if HIP_ENABLED
        fftk_check(rocfft_execution_info_set_work_buffer(info, d_fftwork, fftwork_size),
                   "rocfft_execution_info_set_work_buffer");
#else
        for(auto &e : plans)
        {
            fftk_check(cufftSetWorkArea(e.second.f, d_fftwork), "cufftSetWorkArea");
            fftk_check(cufftSetWorkArea(e.second.b, d_fftwork), "cufftSetWorkArea");
        }
#endif
    }
#if CUDA_ENABLED
    else if(d_fftwork)
    {
        fftk_check(cufftSetWorkArea(pl.f, d_fftwork), "cufftSetWorkArea");
        fftk_check(cufftSetWorkArea(pl.b, d_fftwork), "cufftSetWorkArea");
    }
#endif
    return plans.back().second;
#endif
}

void ExxGpuKpoint::fft_forward(Plans &pl, int nb)
{
    int nexec = batched ? 1 : nb;
    size_t step = transform_bytes(npts, single);
    for(int e = 0; e < nexec; e++)
    {
        void *buf = (void *)((char *)d_work + (size_t)e * step);
#if SYCL_ENABLED
        if(single) oneapi::mkl::dft::compute_forward(*pl.fs, (std::complex<float> *)buf);
        else       oneapi::mkl::dft::compute_forward(*pl.fd, (std::complex<double> *)buf);
#elif HIP_ENABLED
        void *bufs[1] = {buf};
        fftk_check(rocfft_execute(pl.f, bufs, nullptr, info), "forward execute");
#else
        if(single) fftk_check(cufftExecC2C(pl.f, (cufftComplex *)buf, (cufftComplex *)buf, CUFFT_FORWARD), "forward execute");
        else       fftk_check(cufftExecZ2Z(pl.f, (cufftDoubleComplex *)buf, (cufftDoubleComplex *)buf, CUFFT_FORWARD), "forward execute");
#endif
    }
}

void ExxGpuKpoint::fft_inverse(Plans &pl, int nb)
{
    int nexec = batched ? 1 : nb;
    size_t step = transform_bytes(npts, single);
    for(int e = 0; e < nexec; e++)
    {
        void *buf = (void *)((char *)d_work + (size_t)e * step);
#if SYCL_ENABLED
        if(single) oneapi::mkl::dft::compute_backward(*pl.fs, (std::complex<float> *)buf);
        else       oneapi::mkl::dft::compute_backward(*pl.fd, (std::complex<double> *)buf);
#elif HIP_ENABLED
        void *bufs[1] = {buf};
        fftk_check(rocfft_execute(pl.b, bufs, nullptr, info), "inverse execute");
#else
        if(single) fftk_check(cufftExecC2C(pl.b, (cufftComplex *)buf, (cufftComplex *)buf, CUFFT_INVERSE), "inverse execute");
        else       fftk_check(cufftExecZ2Z(pl.b, (cufftDoubleComplex *)buf, (cufftDoubleComplex *)buf, CUFFT_INVERSE), "inverse execute");
#endif
    }
}

void ExxGpuKpoint::BeginK(int nrows_in)
{
    if(nrows_in < 0 || nrows_in > maxrows) throw std::runtime_error("ExxGpuKpoint: more rows than allocated");
    nrows = nrows_in;
    size_t orb = 2 * (size_t)ncomp * npts * sizeof(double);
    if(nrows) rmg::error(gpuMemsetAsync(d_acc, 0, (size_t)nrows * orb, stream));
}

void ExxGpuKpoint::LoadRow(int slot, const std::complex<double> *psi_i_host)
{
    if(slot < 0 || slot >= nrows) throw std::runtime_error("ExxGpuKpoint: row slot out of range");
    size_t orb = 2 * (size_t)ncomp * npts * sizeof(double);
    // psi_i comes from a mmap of the wavefunction file (pageable): stage it through pinned memory.
    gpuStreamSynchronize(stream);
    std::memcpy((void *)h_stage, (const void *)psi_i_host, orb);
    gpuMemcpyAsync((char *)d_psii + (size_t)slot * orb, h_stage, orb, gpuMemcpyHostToDevice, stream);
    gpuStreamSynchronize(stream);
}

void ExxGpuKpoint::SetQ(const std::complex<double> *psi_q_host, int nocc_in, const double *w_host, const double *gfac_dev)
{
    if(nocc_in < 0 || nocc_in > maxocc) throw std::runtime_error("ExxGpuKpoint: more occupied orbitals than allocated");
    // The previous q-point's rows may still be running on the stream and read d_psiq and d_gfac.
    gpuStreamSynchronize(stream);
    nocc = nocc_in;
    size_t orb = 2 * (size_t)ncomp * npts * sizeof(double);
    if(nocc == 0) return;
    gpuMemcpyAsync(d_gfac, gfac_dev, npts * sizeof(double), gpuMemcpyDeviceToDevice, stream);
    // psi_q is pinned (RmgMallocHost), so the copy runs asynchronously on the stream.
    gpuMemcpyAsync(d_psiq, psi_q_host, (size_t)nocc * orb, gpuMemcpyHostToDevice, stream);
    gpuMemcpyAsync(d_w, w_host, (size_t)nocc * sizeof(double), gpuMemcpyHostToDevice, stream);
    gpuStreamSynchronize(stream);
}

// One q-point's contribution to row slot, queued on the stream.
void ExxGpuKpoint::row_q(int slot)
{
    size_t orbd = 2 * (size_t)ncomp * npts;   // doubles per orbital
    const double *psii = d_psii + (size_t)slot * orbd;
    double *acc = d_acc + (size_t)slot * orbd;
    for(int j0 = 0; j0 < nocc; j0 += batch)
    {
        int nb = std::min(batch, nocc - j0);
        Plans &pl = get_plans(nb);
        dim3 grid(kgrid_blocks(npts), nb);
        dim3 agrid(kgrid_blocks(npts));

        if(single) GPU_LAUNCH((kp_pair<float>), grid, KTHREADS, 0, stream, psii, d_psiq, (float *)d_work, j0, ncomp, npts);
        else       GPU_LAUNCH((kp_pair<double>), grid, KTHREADS, 0, stream, psii, d_psiq, (double *)d_work, j0, ncomp, npts);

        fft_forward(pl, nb);

        if(single) GPU_LAUNCH((kp_gfac<float>), grid, KTHREADS, 0, stream, (float *)d_work, d_gfac, npts);
        else       GPU_LAUNCH((kp_gfac<double>), grid, KTHREADS, 0, stream, (double *)d_work, d_gfac, npts);

        fft_inverse(pl, nb);

        if(single) GPU_LAUNCH((kp_accumulate<float>), agrid, KTHREADS, 0, stream, (const float *)d_work, d_psiq, d_w, acc, j0, nb, ncomp, npts);
        else       GPU_LAUNCH((kp_accumulate<double>), agrid, KTHREADS, 0, stream, (const double *)d_work, d_psiq, d_w, acc, j0, nb, ncomp, npts);
    }
}

// Several rows at once: groups of rpb rows, every pair of a group (rpb * nocc <= batch) in one batch.
void ExxGpuKpoint::rows_grouped(int rpb)
{
    for(int r0 = 0; r0 < nrows; r0 += rpb)
    {
        int nr = std::min(rpb, nrows - r0);
        int nb = nr * nocc;
        Plans &pl = get_plans(nb);
        dim3 grid(kgrid_blocks(npts), nb);
        dim3 agrid(kgrid_blocks(npts), nr);

        if(single) GPU_LAUNCH((kp_pair_rows<float>), grid, KTHREADS, 0, stream, d_psii, d_psiq, (float *)d_work, r0, nocc, ncomp, npts);
        else       GPU_LAUNCH((kp_pair_rows<double>), grid, KTHREADS, 0, stream, d_psii, d_psiq, (double *)d_work, r0, nocc, ncomp, npts);

        fft_forward(pl, nb);

        if(single) GPU_LAUNCH((kp_gfac<float>), grid, KTHREADS, 0, stream, (float *)d_work, d_gfac, npts);
        else       GPU_LAUNCH((kp_gfac<double>), grid, KTHREADS, 0, stream, (double *)d_work, d_gfac, npts);

        fft_inverse(pl, nb);

        if(single) GPU_LAUNCH((kp_accumulate_rows<float>), agrid, KTHREADS, 0, stream, (const float *)d_work, d_psiq, d_w, d_acc, r0, nocc, ncomp, npts);
        else       GPU_LAUNCH((kp_accumulate_rows<double>), agrid, KTHREADS, 0, stream, (const double *)d_work, d_psiq, d_w, d_acc, r0, nocc, ncomp, npts);
    }
}

void ExxGpuKpoint::AccumulateRows(void)
{
    if(nocc == 0 || nrows == 0) return;
    static int nq_dbg = 0;
    bool dbg = kp_debug() && nq_dbg < 4;
    double t0 = dbg ? kp_now() : 0.0;
    // A q block smaller than half the batch (distributed q blocks) is batched over several rows, so the
    // transforms stay in full batches; otherwise one row at a time, batched over its pairs.
    int rpb = batch / nocc;
    if(rpb >= 2)
        rows_grouped(rpb);
    else
        for(int slot = 0; slot < nrows; slot++) row_q(slot);
    rmg::error(gpuGetLastError());
    if(dbg)
    {
        gpuStreamSynchronize(stream);
        std::printf("ExxGpuKpoint: q-point %d, %d rows x %d pairs in %.3f s\n", nq_dbg, nrows, nocc, kp_now() - t0);
        std::fflush(stdout);
        nq_dbg++;
    }
}

void ExxGpuKpoint::Wait(void)
{
    gpuStreamSynchronize(stream);
}

void ExxGpuKpoint::GetRow(int slot, std::complex<double> *row_host)
{
    if(slot < 0 || slot >= nrows) throw std::runtime_error("ExxGpuKpoint: row slot out of range");
    size_t orb = 2 * (size_t)ncomp * npts * sizeof(double);
    gpuMemcpyAsync(h_stage, (char *)d_acc + (size_t)slot * orb, orb, gpuMemcpyDeviceToHost, stream);
    gpuStreamSynchronize(stream);
    std::memcpy((void *)row_host, (const void *)h_stage, orb);
}

#endif
