// ============================================================================
// ProlongGpuBatch.cu
// ============================================================================
// Batched GPU wavefunction prolongation and fine-grid charge-density
// accumulation engine (`rmg::ProlongGpuBatch`) paired with RMGDFT's GPU
// RMM-DIIS multigrid eigensolver port (`GetNewRhoGpu` / `GpuSolverBridge`).
//
// Algorithm & Lattice Support:
//   1. Packs state-decomposed coarse orbitals `(cnx, cny, cnz)` into a
//      periodically wrapped padded grid `(cnx + 2*halo_c, cny + 2*halo_c,
//      cnz + 2*halo_c)` with `halo_c = order / 2 + 1`.
//   2. Prolongates coarse orbitals onto the 2x-finer grid `(fnx, fny, fnz)`
//      using RMGDFT's Vandermonde-interpolated / cmix-filtered 1D weights
//      across all supported Bravais lattices:
//        - `LATTICE_ORTHO`      : 3 separable 1D passes (X -> Y -> Z).
//        - `LATTICE_HEXAGONAL` /
//          `LATTICE_HEXAGONAL2` : Coupled 2D XY pass along crystal axes and
//                                 hexagonal diagonal + separable 1D Z pass.
//        - `LATTICE_CUBIC_BC` /
//          `LATTICE_CUBIC_FC`   : Coupled 3D octant interpolation along primary,
//                                 face-diagonal, and body-diagonal directions.
//   3. Optionally computes exact fine-grid L2 norms (`renormalize == true` for
//      norm-conserving pseudopotentials) and accumulates collinear or 4-component
//      noncollinear density matrices (`r00`, `r01_re`, `r01_im`, `r11`).
//   4. Packs per-rank fine-grid sub-boxes into contiguous buckets and reduces/
//      scatters them across `grid_comm_` via `MPI_Reduce_scatter_block`.
// ============================================================================

#if defined(__HIP_PLATFORM_AMD__) || defined(HIP_ENABLED) || defined(__CUDACC__) || defined(CUDA_ENABLED) || SYCL_ENABLED

#include "GpuMemoryEstimate.h"
#include "ProlongGpuBatch.h"
#include "rmg_dev_allocate.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstring>
#include <vector>

#include "gpu_launch.h"

#if SYCL_ENABLED
struct alignas(8) GpuFloatComplex { float x, y; };
struct alignas(16) GpuDoubleComplex { double x, y; };
inline GpuFloatComplex make_gpu_float_complex(float re, float im) { return GpuFloatComplex{re, im}; }
inline GpuDoubleComplex make_gpu_double_complex(double re, double im) { return GpuDoubleComplex{re, im}; }
#define MAKE_FLOAT_COMPLEX make_gpu_float_complex
#define MAKE_DOUBLE_COMPLEX make_gpu_double_complex
#define GPU_MALLOC gpuMalloc
#define GPU_FREE gpuFree
#define GPU_MEMSET_ASYNC gpuMemsetAsync
#define GPU_MEMCPY_ASYNC gpuMemcpyAsync
#define GPU_MEMCPY_H2D gpuMemcpyHostToDevice
#define GPU_MEMCPY_D2H gpuMemcpyDeviceToHost
#define GPU_MEMCPY_D2D gpuMemcpyDeviceToDevice
#define GPU_STREAM_SYNC gpuStreamSynchronize
#elif defined(__HIP_PLATFORM_AMD__) || defined(HIP_ENABLED)
#include <hip/hip_runtime.h>
#include <hip/hip_complex.h>
using GpuFloatComplex = hipFloatComplex;
using GpuDoubleComplex = hipDoubleComplex;
#define MAKE_FLOAT_COMPLEX make_hipFloatComplex
#define MAKE_DOUBLE_COMPLEX make_hipDoubleComplex
#define GPU_MALLOC hipMalloc
#define GPU_FREE hipFree
#define GPU_MEMSET_ASYNC hipMemsetAsync
#define GPU_MEMCPY_ASYNC hipMemcpyAsync
#define GPU_MEMCPY_H2D hipMemcpyHostToDevice
#define GPU_MEMCPY_D2H hipMemcpyDeviceToHost
#define GPU_MEMCPY_D2D hipMemcpyDeviceToDevice
#define GPU_STREAM_SYNC hipStreamSynchronize
#else
#include <cuda_runtime.h>
#include <cuComplex.h>
using GpuFloatComplex = cuFloatComplex;
using GpuDoubleComplex = cuDoubleComplex;
#define MAKE_FLOAT_COMPLEX make_cuFloatComplex
#define MAKE_DOUBLE_COMPLEX make_cuDoubleComplex
#define GPU_MALLOC cudaMalloc
#define GPU_FREE cudaFree
#define GPU_MEMSET_ASYNC cudaMemsetAsync
#define GPU_MEMCPY_ASYNC cudaMemcpyAsync
#define GPU_MEMCPY_H2D cudaMemcpyHostToDevice
#define GPU_MEMCPY_D2H cudaMemcpyDeviceToHost
#define GPU_MEMCPY_D2D cudaMemcpyDeviceToDevice
#define GPU_STREAM_SYNC cudaStreamSynchronize
#endif

namespace rmg {
namespace {

// Squared modulus |v|^2 promoted to FP64 for accurate density and norm sums.
__device__ __forceinline__ double norm2_val(float v) {
    double d = static_cast<double>(v);
    return d * d;
}
__device__ __forceinline__ double norm2_val(double v) { return v * v; }
__device__ __forceinline__ double norm2_val(GpuFloatComplex v) {
    double re = v.x, im = v.y;
    return re * re + im * im;
}
__device__ __forceinline__ double norm2_val(GpuDoubleComplex v) {
    return v.x * v.x + v.y * v.y;
}

// Accumulates the 2x2 spin-density matrix components for a 2-component
// noncollinear spinor (u, d) weighted by `w = occ * kweight`:
//   r00 += w * |u|^2,  r11 += w * |d|^2,  r01 += w * u * conj(d)
__device__ __forceinline__ void accumulate_noncoll_density(
    GpuFloatComplex u, GpuFloatComplex d, double w,
    double &r00, double &r11, double &r01_re, double &r01_im) {
    double ur = u.x, ui = u.y, dr = d.x, di = d.y;
    r00 += w * (ur * ur + ui * ui);
    r11 += w * (dr * dr + di * di);
    r01_re += 2.0 * w * (ur * dr + ui * di);
    r01_im += 2.0 * w * (ui * dr - ur * di);
}

__device__ __forceinline__ void accumulate_noncoll_density(
    GpuDoubleComplex u, GpuDoubleComplex d, double w,
    double &r00, double &r11, double &r01_re, double &r01_im) {
    double ur = u.x, ui = u.y, dr = d.x, di = d.y;
    r00 += w * (ur * ur + ui * ui);
    r11 += w * (dr * dr + di * di);
    r01_re += 2.0 * w * (ur * dr + ui * di);
    r01_im += 2.0 * w * (ui * dr - ur * di);
}

__device__ __forceinline__ void accumulate_noncoll_density(
    float, float, double, double &, double &, double &, double &) {}
__device__ __forceinline__ void accumulate_noncoll_density(
    double, double, double, double &, double &, double &, double &) {}

// Overloaded scalar multiplication, zero initialization, and addition helpers
// supporting real and complex FP32/FP64 wavefunction types.
__device__ __forceinline__ float scale_complex(float v, float s) { return v * s; }
__device__ __forceinline__ double scale_complex(double v, double s) { return v * s; }
__device__ __forceinline__ GpuFloatComplex scale_complex(GpuFloatComplex v, float s) {
    return MAKE_FLOAT_COMPLEX(v.x * s, v.y * s);
}
__device__ __forceinline__ GpuDoubleComplex scale_complex(GpuDoubleComplex v, double s) {
    return MAKE_DOUBLE_COMPLEX(v.x * s, v.y * s);
}

__device__ __forceinline__ float zero_val(float) { return 0.0f; }
__device__ __forceinline__ double zero_val(double) { return 0.0; }
__device__ __forceinline__ GpuFloatComplex zero_val(GpuFloatComplex) {
    return MAKE_FLOAT_COMPLEX(0.0f, 0.0f);
}
__device__ __forceinline__ GpuDoubleComplex zero_val(GpuDoubleComplex) {
    return MAKE_DOUBLE_COMPLEX(0.0, 0.0);
}

__device__ __forceinline__ float add_val(float a, float b) { return a + b; }
__device__ __forceinline__ double add_val(double a, double b) { return a + b; }
__device__ __forceinline__ GpuFloatComplex add_val(GpuFloatComplex a, GpuFloatComplex b) {
    return MAKE_FLOAT_COMPLEX(a.x + b.x, a.y + b.y);
}
__device__ __forceinline__ GpuDoubleComplex add_val(GpuDoubleComplex a, GpuDoubleComplex b) {
    return MAKE_DOUBLE_COMPLEX(a.x + b.x, a.y + b.y);
}

// Euclidean modulo wrap into `[0, n - 1]`.
__device__ __forceinline__ int wrap_mod(int i, int n) {
    int r = i % n;
    return r < 0 ? r + n : r;
}
// ============================================================================
// pack_padded_coarse_kernel
// ============================================================================
// Extracts the interior coarse-grid orbitals `[cnx, cny, cnz]` from solver
// buffers padded with `(in_hx, in_hy, in_hz)` halos and writes them into a
// periodic-wrapped staging buffer with `halo_c = order / 2 + 1` ghost layers
// on all sides so prolongation stencils never branch on boundary conditions.
// ============================================================================
template <typename T>
__global__ void pack_padded_coarse_kernel(
    const T * __restrict__ src, T * __restrict__ dst,
    int num_states, int cnx, int cny, int cnz,
    int in_hx, int in_hy, int in_hz, int halo_c)
{
    const int pad_nx = cnx + 2 * halo_c;
    const int pad_ny = cny + 2 * halo_c;
    const int pad_nz = cnz + 2 * halo_c;
    const size_t pad_vol = static_cast<size_t>(pad_nx) * pad_ny * pad_nz;

    const int in_nx = cnx + 2 * in_hx;
    const int in_ny = cny + 2 * in_hy;
    const int in_nz = cnz + 2 * in_hz;
    const size_t in_vol = static_cast<size_t>(in_nx) * in_ny * in_nz;

    size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= static_cast<size_t>(num_states) * pad_vol) return;

    int st = static_cast<int>(idx / pad_vol);
    size_t rem = idx % pad_vol;
    int px = static_cast<int>(rem / (static_cast<size_t>(pad_ny) * pad_nz));
    rem %= (static_cast<size_t>(pad_ny) * pad_nz);
    int py = static_cast<int>(rem / pad_nz);
    int pz = static_cast<int>(rem % pad_nz);

    int gx = wrap_mod(px - halo_c, cnx);
    int gy = wrap_mod(py - halo_c, cny);
    int gz = wrap_mod(pz - halo_c, cnz);

    size_t src_off = static_cast<size_t>(st) * in_vol
                   + (static_cast<size_t>(gx + in_hx) * in_ny + (gy + in_hy)) * in_nz
                   + static_cast<size_t>(gz + in_hz);
    dst[idx] = src[src_off];
}

// ============================================================================
// prolong_x_kernel
// ============================================================================
// Separable ORTHO Pass 1: X [pad_nx, pad_ny, pad_nz] -> [fnx, pad_ny, pad_nz].
// Even fine X-indices (`fx & 1 == 0`) copy directly from the parent coarse
// node; odd indices (`fx & 1 == 1`) interpolate `order` neighbors via `w1d`.
// ============================================================================
template <typename T, typename RealT>
__global__ void prolong_x_kernel(
    const T * __restrict__ src, T * __restrict__ dst,
    const double * __restrict__ w1d, int order,
    int num_states, int fnx, int pad_nx, int pad_ny, int pad_nz, int halo_c)
{
    const int half = order / 2;
    const size_t src_vol = static_cast<size_t>(pad_nx) * pad_ny * pad_nz;
    const size_t dst_vol = static_cast<size_t>(fnx) * pad_ny * pad_nz;

    size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= static_cast<size_t>(num_states) * dst_vol) return;

    int st = static_cast<int>(idx / dst_vol);
    size_t rem = idx % dst_vol;
    int fx = static_cast<int>(rem / (static_cast<size_t>(pad_ny) * pad_nz));
    rem %= (static_cast<size_t>(pad_ny) * pad_nz);
    int py = static_cast<int>(rem / pad_nz);
    int pz = static_cast<int>(rem % pad_nz);

    int ix = fx >> 1, ox = fx & 1;
    if (ox == 0) {
        size_t s_off = static_cast<size_t>(st) * src_vol
                     + (static_cast<size_t>(ix + halo_c) * pad_ny + py) * pad_nz + pz;
        dst[idx] = src[s_off];
        return;
    }

    T acc = zero_val(T{});
    int base_x = ix + halo_c - half + 1;
    for (int d = 0; d < order; ++d) {
        RealT w = static_cast<RealT>(w1d[d]);
        size_t s_off = static_cast<size_t>(st) * src_vol
                     + (static_cast<size_t>(base_x + d) * pad_ny + py) * pad_nz + pz;
        acc = add_val(acc, scale_complex(src[s_off], w));
    }
    dst[idx] = acc;
}

// ============================================================================
// prolong_y_kernel
// ============================================================================
// Separable ORTHO Pass 2: Y [fnx, pad_ny, pad_nz] -> [fnx, fny, pad_nz].
// Even fine Y-indices (`fy & 1 == 0`) copy directly; odd indices interpolate
// `order` neighbors along Y via `w1d`.
// ============================================================================
template <typename T, typename RealT>
__global__ void prolong_y_kernel(
    const T * __restrict__ src, T * __restrict__ dst,
    const double * __restrict__ w1d, int order,
    int num_states, int fnx, int fny, int pad_ny, int pad_nz, int halo_c)
{
    const int half = order / 2;
    const size_t src_vol = static_cast<size_t>(fnx) * pad_ny * pad_nz;
    const size_t dst_vol = static_cast<size_t>(fnx) * fny * pad_nz;

    size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= static_cast<size_t>(num_states) * dst_vol) return;

    int st = static_cast<int>(idx / dst_vol);
    size_t rem = idx % dst_vol;
    int fx = static_cast<int>(rem / (static_cast<size_t>(fny) * pad_nz));
    rem %= (static_cast<size_t>(fny) * pad_nz);
    int fy = static_cast<int>(rem / pad_nz);
    int pz = static_cast<int>(rem % pad_nz);

    int iy = fy >> 1, oy = fy & 1;
    if (oy == 0) {
        size_t s_off = static_cast<size_t>(st) * src_vol
                     + (static_cast<size_t>(fx) * pad_ny + (iy + halo_c)) * pad_nz + pz;
        dst[idx] = src[s_off];
        return;
    }

    T acc = zero_val(T{});
    int base_y = iy + halo_c - half + 1;
    for (int d = 0; d < order; ++d) {
        RealT w = static_cast<RealT>(w1d[d]);
        size_t s_off = static_cast<size_t>(st) * src_vol
                     + (static_cast<size_t>(fx) * pad_ny + (base_y + d)) * pad_nz + pz;
        acc = add_val(acc, scale_complex(src[s_off], w));
    }
    dst[idx] = acc;
}

// ============================================================================
// prolong_z_kernel
// ============================================================================
// Separable ORTHO Pass 3 (also shared by HEXAGONAL / HEXAGONAL2):
// Z [fnx, fny, pad_nz] -> [fnx, fny, fnz].
// ============================================================================
template <typename T, typename RealT>
__global__ void prolong_z_kernel(
    const T * __restrict__ src, T * __restrict__ dst,
    const double * __restrict__ w1d, int order,
    int num_states, int fnx, int fny, int fnz, int pad_nz, int halo_c)
{
    const int half = order / 2;
    const size_t src_vol = static_cast<size_t>(fnx) * fny * pad_nz;
    const size_t dst_vol = static_cast<size_t>(fnx) * fny * fnz;

    size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= static_cast<size_t>(num_states) * dst_vol) return;

    int st = static_cast<int>(idx / dst_vol);
    size_t rem = idx % dst_vol;
    int fx = static_cast<int>(rem / (static_cast<size_t>(fny) * fnz));
    rem %= (static_cast<size_t>(fny) * fnz);
    int fy = static_cast<int>(rem / fnz);
    int fz = static_cast<int>(rem % fnz);

    int iz = fz >> 1, oz = fz & 1;
    if (oz == 0) {
        size_t s_off = static_cast<size_t>(st) * src_vol
                     + (static_cast<size_t>(fx) * fny + fy) * pad_nz + (iz + halo_c);
        dst[idx] = src[s_off];
        return;
    }

    T acc = zero_val(T{});
    int base_z = iz + halo_c - half + 1;
    for (int d = 0; d < order; ++d) {
        RealT w = static_cast<RealT>(w1d[d]);
        size_t s_off = static_cast<size_t>(st) * src_vol
                     + (static_cast<size_t>(fx) * fny + fy) * pad_nz + (base_z + d);
        acc = add_val(acc, scale_complex(src[s_off], w));
    }
    dst[idx] = acc;
}
// ============================================================================
// prolong_hex_xy_kernel
// ============================================================================
// Coupled 2D XY pass for HEXAGONAL / HEXAGONAL2:
// [pad_nx, pad_ny, pad_nz] -> [fnx, fny, pad_nz].
// Interpolates along X (`ox == 1, oy == 0`), Y (`ox == 0, oy == 1`), or the
// coupled hexagonal diagonal (`ox == 1, oy == 1`: `+k` for HEXAGONAL, `-k` for
// HEXAGONAL2) using 1D weights `w1d`, followed by `prolong_z_kernel`.
// ============================================================================
template <typename T, typename RealT>
__global__ void prolong_hex_xy_kernel(
    const T * __restrict__ src, T * __restrict__ dst,
    const double * __restrict__ w1d, int order, bool is_hex2,
    int num_states, int fnx, int fny, int pad_nx, int pad_ny, int pad_nz, int halo_c)
{
    const int half = order / 2;
    const size_t src_vol = static_cast<size_t>(pad_nx) * pad_ny * pad_nz;
    const size_t dst_vol = static_cast<size_t>(fnx) * fny * pad_nz;

    size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= static_cast<size_t>(num_states) * dst_vol) return;

    int st = static_cast<int>(idx / dst_vol);
    size_t rem = idx % dst_vol;
    int fx = static_cast<int>(rem / (static_cast<size_t>(fny) * pad_nz));
    rem %= (static_cast<size_t>(fny) * pad_nz);
    int fy = static_cast<int>(rem / pad_nz);
    int pz = static_cast<int>(rem % pad_nz);

    int ix = fx >> 1, ox = fx & 1;
    int iy = fy >> 1, oy = fy & 1;
    int cx = ix + halo_c;
    int cy = iy + halo_c;

    if (ox == 0 && oy == 0) {
        dst[idx] = src[static_cast<size_t>(st) * src_vol + (static_cast<size_t>(cx) * pad_ny + cy) * pad_nz + pz];
        return;
    }

    T acc = zero_val(T{});
    if (ox == 1 && oy == 0) {
        for (int k = 0; k < order; ++k) {
            RealT w = static_cast<RealT>(w1d[k]);
            int sx = cx - half + 1 + k;
            acc = add_val(acc, scale_complex(src[static_cast<size_t>(st) * src_vol + (static_cast<size_t>(sx) * pad_ny + cy) * pad_nz + pz], w));
        }
    } else if (ox == 0 && oy == 1) {
        for (int k = 0; k < order; ++k) {
            RealT w = static_cast<RealT>(w1d[k]);
            int sy = cy - half + 1 + k;
            acc = add_val(acc, scale_complex(src[static_cast<size_t>(st) * src_vol + (static_cast<size_t>(cx) * pad_ny + sy) * pad_nz + pz], w));
        }
    } else {
        for (int k = 0; k < order; ++k) {
            RealT w = static_cast<RealT>(w1d[k]);
            int sx = cx - half + 1 + k;
            int sy = is_hex2 ? (cy + half - k) : (cy - half + 1 + k);
            acc = add_val(acc, scale_complex(src[static_cast<size_t>(st) * src_vol + (static_cast<size_t>(sx) * pad_ny + sy) * pad_nz + pz], w));
        }
    }
    dst[idx] = acc;
}

// ============================================================================
// prolong_bcc_fcc_kernel
// ============================================================================
// Coupled 3D kernel for CUBIC_BC (is_fcc = false) and CUBIC_FC (is_fcc = true):
// Dispatches on the 3-bit fine sub-cell octant `(ox, oy, oz)` to interpolate
// along primary axes (oct 4, 2, 1), face diagonals (oct 6, 5, 3), or body
// diagonals (oct 7: single body diagonal for BCC, average of 3 body diagonals
// for FCC).
// ============================================================================
template <typename T, typename RealT>
__global__ void prolong_bcc_fcc_kernel(
    const T * __restrict__ src, T * __restrict__ dst,
    const double * __restrict__ w1d, int order, bool is_fcc,
    int num_states, int fnx, int fny, int fnz,
    int pad_nx, int pad_ny, int pad_nz, int halo_c)
{
    const int half = order / 2;
    const size_t src_vol = static_cast<size_t>(pad_nx) * pad_ny * pad_nz;
    const size_t dst_vol = static_cast<size_t>(fnx) * fny * fnz;

    size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= static_cast<size_t>(num_states) * dst_vol) return;

    int st = static_cast<int>(idx / dst_vol);
    size_t rem = idx % dst_vol;
    int fx = static_cast<int>(rem / (static_cast<size_t>(fny) * fnz));
    rem %= (static_cast<size_t>(fny) * fnz);
    int fy = static_cast<int>(rem / fnz);
    int fz = static_cast<int>(rem % fnz);

    int ix = fx >> 1, ox = fx & 1;
    int iy = fy >> 1, oy = fy & 1;
    int iz = fz >> 1, oz = fz & 1;
    int cx = ix + halo_c;
    int cy = iy + halo_c;
    int cz = iz + halo_c;

    auto fetch = [&](int sx, int sy, int sz) -> T {
        return src[static_cast<size_t>(st) * src_vol +
                   (static_cast<size_t>(sx) * pad_ny + sy) * pad_nz + sz];
    };

    int oct = (ox << 2) | (oy << 1) | oz;
    if (oct == 0) {
        dst[idx] = fetch(cx, cy, cz);
        return;
    }

    T acc = zero_val(T{});
    if (oct == 4) { // (1,0,0)
        for (int k = -half + 1; k <= half; ++k) {
            RealT w = static_cast<RealT>(w1d[k + half - 1]);
            acc = add_val(acc, scale_complex(fetch(cx + k, cy, cz), w));
        }
    } else if (oct == 2) { // (0,1,0)
        for (int k = -half + 1; k <= half; ++k) {
            RealT w = static_cast<RealT>(w1d[k + half - 1]);
            acc = add_val(acc, scale_complex(fetch(cx, cy + k, cz), w));
        }
    } else if (oct == 1) { // (0,0,1)
        for (int k = -half + 1; k <= half; ++k) {
            RealT w = static_cast<RealT>(w1d[k + half - 1]);
            acc = add_val(acc, scale_complex(fetch(cx, cy, cz + k), w));
        }
    } else if (oct == 6) { // (1,1,0)
        for (int k = -half + 1; k <= half; ++k) {
            RealT w = static_cast<RealT>(w1d[k + half - 1]);
            int ky = is_fcc ? (-k + 1) : k;
            acc = add_val(acc, scale_complex(fetch(cx + k, cy + ky, cz), w));
        }
    } else if (oct == 5) { // (1,0,1)
        for (int k = -half + 1; k <= half; ++k) {
            RealT w = static_cast<RealT>(w1d[k + half - 1]);
            int kz = is_fcc ? (-k + 1) : k;
            acc = add_val(acc, scale_complex(fetch(cx + k, cy, cz + kz), w));
        }
    } else if (oct == 3) { // (0,1,1)
        for (int k = -half + 1; k <= half; ++k) {
            RealT w = static_cast<RealT>(w1d[k + half - 1]);
            int kz = is_fcc ? (-k + 1) : k;
            acc = add_val(acc, scale_complex(fetch(cx, cy + k, cz + kz), w));
        }
    } else { // (1,1,1)
        if (!is_fcc) {
            for (int k = -half + 1; k <= half; ++k) {
                RealT w = static_cast<RealT>(w1d[k + half - 1]);
                acc = add_val(acc, scale_complex(fetch(cx + k, cy + k, cz + k), w));
            }
        } else {
            for (int k = -half + 1; k <= half; ++k) {
                RealT w = static_cast<RealT>(w1d[k + half - 1] / 3.0);
                acc = add_val(acc, scale_complex(fetch(cx + k, cy + k, cz - k + 1), w));
                acc = add_val(acc, scale_complex(fetch(cx + k, cy - k + 1, cz + k), w));
                acc = add_val(acc, scale_complex(fetch(cx - k + 1, cy + k, cz + k), w));
            }
        }
    }
    dst[idx] = acc;
}
// ============================================================================
// fine_norm_sq_kernel & finalize_norm_sq_kernel
// ============================================================================
// Two-stage parallel reduction computing sum_{fine_vol} (|psi_up|^2 + |psi_dn|^2)
// in FP64 precision per prolonged state (used when norm-conserving
// pseudopotentials renormalize prolonged wavefunctions on the fine grid).
// ============================================================================
template <typename T>
__global__ void fine_norm_sq_kernel(
    const T * __restrict__ fine_up,
    const T * __restrict__ fine_dn,
    double * __restrict__ partial_norm_sq,
    int num_states, size_t fine_vol, bool noncollinear)
{
    int st = blockIdx.y;
    if (st >= num_states) return;

    double local_sum = 0.0;
    size_t stride = static_cast<size_t>(gridDim.x) * blockDim.x;
    size_t base = static_cast<size_t>(st) * fine_vol;

    for (size_t i = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
         i < fine_vol; i += stride) {
        local_sum += norm2_val(fine_up[base + i]);
        if (noncollinear) local_sum += norm2_val(fine_dn[base + i]);
    }

    GPU_SHARED_ARRAY(double, sdata, 256);
    int tid = threadIdx.x;
    sdata[tid] = local_sum;
    __syncthreads();

    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (tid < s) sdata[tid] += sdata[tid + s];
        __syncthreads();
    }
    if (tid == 0) {
        partial_norm_sq[st * gridDim.x + blockIdx.x] = sdata[0];
    }
}

__global__ void finalize_norm_sq_kernel(
    const double * __restrict__ partial_norm_sq,
    double * __restrict__ norm_sq,
    int num_states, int norm_blocks)
{
    int st = blockIdx.x;
    if (st >= num_states) return;

    double sum = 0.0;
    const double *p = partial_norm_sq + st * norm_blocks;
    for (int b = threadIdx.x; b < norm_blocks; b += blockDim.x) {
        sum += p[b];
    }

    GPU_SHARED_ARRAY(double, sdata, 256);
    int tid = threadIdx.x;
    sdata[tid] = sum;
    __syncthreads();

    for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
        if (tid < s) sdata[tid] += sdata[tid + s];
        __syncthreads();
    }
    if (tid == 0) norm_sq[st] = sdata[0];
}

// ============================================================================
// fine_accum_density_kernel
// ============================================================================
// Accumulates weighted fine-grid electron density (or 4-component noncollinear
// spin-density matrix) across `num_states` prolonged orbitals into `rho_band`.
// ============================================================================
template <typename T>
__global__ void fine_accum_density_kernel(
    const T * __restrict__ fine_up,
    const T * __restrict__ fine_dn,
    const double * __restrict__ occ,
    const double * __restrict__ norm_sq,
    double * __restrict__ rho_band,
    int num_states, size_t fine_vol,
    double kweight, double dv_fine,
    bool renormalize, bool noncollinear)
{
    size_t vox = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (vox >= fine_vol) return;

    double r00 = 0.0, r11 = 0.0, r01_re = 0.0, r01_im = 0.0;

    for (int st = 0; st < num_states; ++st) {
        double w_occ = occ[st] * kweight;
        if (w_occ == 0.0) continue;
        if (renormalize) {
            double nsq = norm_sq[st] * dv_fine;
            if (nsq > 1.0e-30) w_occ /= nsq;
        }
        size_t off = static_cast<size_t>(st) * fine_vol + vox;
        if (!noncollinear) {
            r00 += w_occ * norm2_val(fine_up[off]);
        } else {
            accumulate_noncoll_density(fine_up[off], fine_dn[off], w_occ,
                                       r00, r11, r01_re, r01_im);
        }
    }

    if (!noncollinear) {
        rho_band[vox] += r00;
    } else {
        rho_band[0 * fine_vol + vox] += r00;
        rho_band[1 * fine_vol + vox] += r01_re;
        rho_band[2 * fine_vol + vox] += r01_im;
        rho_band[3 * fine_vol + vox] += r11;
    }
}

// ============================================================================
// pack_scatter_buckets_kernel & add_reduced_buckets_kernel
// ============================================================================
// Packs each fine-grid voxel `(fx, fy, fz)` from `rho_band` into the target
// domain-decomposed MPI rank `r`'s contiguous bucket in `rho_send` for
// `MPI_Reduce_scatter_block`, and optionally adds reduced buckets into an
// existing density buffer (`add_to_existing_rho == true`).
// ============================================================================
__global__ void pack_scatter_buckets_kernel(
    const double * __restrict__ rho_band,
    double * __restrict__ rho_send,
    int fnx, int fny, int fnz,
    int pey, int pez, int factor, size_t bucket_stride,
    const int * __restrict__ map_x,
    const int * __restrict__ map_y,
    const int * __restrict__ map_z,
    const int * __restrict__ grid_rank)
{
    size_t fine_vol = static_cast<size_t>(fnx) * fny * fnz;
    size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= fine_vol) return;

    int fx = static_cast<int>(idx / (static_cast<size_t>(fny) * fnz));
    size_t rem = idx % (static_cast<size_t>(fny) * fnz);
    int fy = static_cast<int>(rem / fnz);
    int fz = static_cast<int>(rem % fnz);

    int bx = map_x[3 * fx + 0], ox = map_x[3 * fx + 1], nx = map_x[3 * fx + 2];
    int by = map_y[3 * fy + 0], oy = map_y[3 * fy + 1], ny = map_y[3 * fy + 2];
    int bz = map_z[3 * fz + 0], oz = map_z[3 * fz + 1], nz = map_z[3 * fz + 2];

    int r = grid_rank[(bx * pey + by) * pez + bz];
    size_t sub_vox = (static_cast<size_t>(fx - ox) * ny + (fy - oy)) * nz + (fz - oz);
    size_t dst_base = static_cast<size_t>(r) * factor * bucket_stride;

    for (int c = 0; c < factor; ++c) {
        rho_send[dst_base + static_cast<size_t>(c) * bucket_stride + sub_vox] =
            rho_band[static_cast<size_t>(c) * fine_vol + idx];
    }
}

__global__ void add_reduced_buckets_kernel(
    const double * __restrict__ src,
    double * __restrict__ dst,
    size_t elems)
{
    size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx < elems) dst[idx] += src[idx];
}
// ============================================================================
// solve_vandermonde_1d & build_rmg_prolong_1d
// ============================================================================
// Constructs RMGDFT's 1D polynomial prolongation weights (`order` taps at
// midpoint `fraction = 0.5`), blending the `order`-point Lagrange/Vandermonde
// interpolant with the `(order - 2)`-point interpolant via `cmix` (matching
// RMGDFT's `Prolong::prolong_init` high-frequency filter).
// ============================================================================
std::vector<double> solve_vandermonde_1d(int ord, double fraction) {
    std::vector<double> A(static_cast<size_t>(ord) * ord, 0.0);
    std::vector<double> b(static_cast<size_t>(ord), 0.0);
    b[0] = 1.0;

    for (int iy = 0; iy < ord; ++iy) {
        double d = iy + 1.0 - fraction - 0.5 * ord;
        double p = 1.0;
        for (int ix = 0; ix < ord; ++ix) {
            A[static_cast<size_t>(ix) * ord + iy] = p;
            p *= d;
        }
    }

    for (int k = 0; k < ord; ++k) {
        int piv = k;
        double max_v = std::abs(A[static_cast<size_t>(k) * ord + k]);
        for (int i = k + 1; i < ord; ++i) {
            double v = std::abs(A[static_cast<size_t>(i) * ord + k]);
            if (v > max_v) { max_v = v; piv = i; }
        }
        if (piv != k) {
            for (int j = k; j < ord; ++j)
                std::swap(A[static_cast<size_t>(k) * ord + j], A[static_cast<size_t>(piv) * ord + j]);
            std::swap(b[k], b[piv]);
        }
        double diag = A[static_cast<size_t>(k) * ord + k];
        for (int i = k + 1; i < ord; ++i) {
            double f = A[static_cast<size_t>(i) * ord + k] / diag;
            for (int j = k + 1; j < ord; ++j)
                A[static_cast<size_t>(i) * ord + j] -= f * A[static_cast<size_t>(k) * ord + j];
            b[i] -= f * b[k];
        }
    }
    for (int i = ord - 1; i >= 0; --i) {
        double s = b[i];
        for (int j = i + 1; j < ord; ++j)
            s -= A[static_cast<size_t>(i) * ord + j] * b[j];
        b[i] = s / A[static_cast<size_t>(i) * ord + i];
    }
    return b;
}

std::vector<double> build_rmg_prolong_1d(int order, double cmix, double fraction) {
    std::vector<double> coef(static_cast<size_t>(order), 0.0);
    if (order <= 0) return coef;

    auto b1 = solve_vandermonde_1d(order, fraction);
    double mix = (order == 2) ? 0.0 : cmix;
    for (int ix = 0; ix < order; ++ix) {
        coef[ix] = (1.0 + mix) * b1[ix];
    }
    if (order == 2) return coef;

    int order2 = order - 2;
    auto b2 = solve_vandermonde_1d(order2, fraction);
    for (int ix = 0; ix < order2; ++ix) {
        coef[ix + 1] -= mix * b2[ix];
    }
    return coef;
}

} // namespace

// ============================================================================
// ProlongGpuBatch::ProlongGpuBatch
// ============================================================================
// Builds fine-voxel -> MPI-rank lookup tables (`d_map_x_`, `d_map_y_`,
// `d_map_z_`, `d_grid_rank_`), uploads the 1D prolongation filter weights
// (`d_w1d_`), and allocates all-to-all density scatter staging buffers.
// ============================================================================
ProlongGpuBatch::ProlongGpuBatch(
    int order, double cmix, ProlongLattice lattice,
    int coarse_nx, int coarse_ny, int coarse_nz,
    int pex, int pey, int pez,
    const std::vector<int> &fine_dims,
    const std::vector<int> &fine_offs,
    MPI_Comm grid_comm,
    bool use_gpu_aware_mpi)
    : order_(order), cmix_(cmix), lattice_(lattice),
      cnx_(coarse_nx), cny_(coarse_ny), cnz_(coarse_nz),
      fnx_(2 * coarse_nx), fny_(2 * coarse_ny), fnz_(2 * coarse_nz),
      pex_(pex), pey_(pey), pez_(pez),
      n_ranks_(pex * pey * pez), grid_comm_(grid_comm),
      use_gpu_aware_mpi_(use_gpu_aware_mpi),
      fine_dims_(fine_dims), fine_offs_(fine_offs)
{
    MPI_Comm_rank(grid_comm_, &my_rank_);

    cband_z0_ = 0;
    cband_nz_ = cnz_;
    band_z0_ = 0;
    band_nz_ = fnz_;

    halo_c_ = order_ / 2 + 1;
    padded_cz0_ = -halo_c_;
    padded_cnz_ = cnz_ + 2 * halo_c_;

    my_fine_nx_ = fine_dims_[3 * my_rank_ + 0];
    my_fine_ny_ = fine_dims_[3 * my_rank_ + 1];
    my_fine_nz_ = fine_dims_[3 * my_rank_ + 2];

    bucket_stride_ = 0;
    for (int r = 0; r < n_ranks_; ++r) {
        size_t vol = static_cast<size_t>(fine_dims_[3 * r + 0])
                   * fine_dims_[3 * r + 1]
                   * fine_dims_[3 * r + 2];
        bucket_stride_ = std::max(bucket_stride_, vol);
    }

    // Build 1D fine-coordinate -> (Cartesian PE index, local offset, local extent) maps.
    auto build_axis_map = [&](int axis, int fdim, std::vector<int> &unique_offs) {
        for (int r = 0; r < n_ranks_; ++r) {
            unique_offs.push_back(fine_offs_[3 * r + axis]);
        }
        std::sort(unique_offs.begin(), unique_offs.end());
        unique_offs.erase(std::unique(unique_offs.begin(), unique_offs.end()), unique_offs.end());

        std::vector<int> axis_map(3 * fdim, 0);
        for (int r = 0; r < n_ranks_; ++r) {
            int off = fine_offs_[3 * r + axis];
            int dim = fine_dims_[3 * r + axis];
            int b = static_cast<int>(std::lower_bound(unique_offs.begin(), unique_offs.end(), off) - unique_offs.begin());
            for (int i = off; i < off + dim; ++i) {
                axis_map[3 * i + 0] = b;
                axis_map[3 * i + 1] = off;
                axis_map[3 * i + 2] = dim;
            }
        }
        return axis_map;
    };

    std::vector<int> ux, uy, uz;
    auto h_map_x = build_axis_map(0, fnx_, ux);
    auto h_map_y = build_axis_map(1, fny_, uy);
    auto h_map_z = build_axis_map(2, fnz_, uz);

    std::vector<int> h_grid_rank(static_cast<size_t>(pex_) * pey_ * pez_, 0);
    for (int r = 0; r < n_ranks_; ++r) {
        int bx = static_cast<int>(std::lower_bound(ux.begin(), ux.end(), fine_offs_[3 * r + 0]) - ux.begin());
        int by = static_cast<int>(std::lower_bound(uy.begin(), uy.end(), fine_offs_[3 * r + 1]) - uy.begin());
        int bz = static_cast<int>(std::lower_bound(uz.begin(), uz.end(), fine_offs_[3 * r + 2]) - uz.begin());
        h_grid_rank[(bx * pey_ + by) * pez_ + bz] = r;
    }

    GPU_MALLOC((void **)&d_map_x_, h_map_x.size() * sizeof(int));
    GPU_MALLOC((void **)&d_map_y_, h_map_y.size() * sizeof(int));
    GPU_MALLOC((void **)&d_map_z_, h_map_z.size() * sizeof(int));
    GPU_MALLOC((void **)&d_grid_rank_, h_grid_rank.size() * sizeof(int));
    GPU_MEMCPY_ASYNC(d_map_x_, h_map_x.data(), h_map_x.size() * sizeof(int), GPU_MEMCPY_H2D, 0);
    GPU_MEMCPY_ASYNC(d_map_y_, h_map_y.data(), h_map_y.size() * sizeof(int), GPU_MEMCPY_H2D, 0);
    GPU_MEMCPY_ASYNC(d_map_z_, h_map_z.data(), h_map_z.size() * sizeof(int), GPU_MEMCPY_H2D, 0);
    GPU_MEMCPY_ASYNC(d_grid_rank_, h_grid_rank.data(), h_grid_rank.size() * sizeof(int), GPU_MEMCPY_H2D, 0);

    std::vector<double> w1d = build_rmg_prolong_1d(order_, cmix_, 0.5);
    GPU_MALLOC((void **)&d_w1d_, static_cast<size_t>(order_) * sizeof(double));
    GPU_MEMCPY_ASYNC(d_w1d_, w1d.data(), static_cast<size_t>(order_) * sizeof(double), GPU_MEMCPY_H2D, 0);

    size_t alltoall_elems = 4 * static_cast<size_t>(n_ranks_) * bucket_stride_;
    GPU_MALLOC((void **)&d_rho_send_, alltoall_elems * sizeof(double));
    GPU_MALLOC((void **)&d_rho_recv_, 4 * bucket_stride_ * sizeof(double));
    GPU_STREAM_SYNC(0);
}

// Frees persistent device coordinate maps, prolongation weights, and MPI scatter buffers.
ProlongGpuBatch::~ProlongGpuBatch() {
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (finalized) return;
    if (d_w1d_) GPU_FREE(d_w1d_);
    if (d_map_x_) GPU_FREE(d_map_x_);
    if (d_map_y_) GPU_FREE(d_map_y_);
    if (d_map_z_) GPU_FREE(d_map_z_);
    if (d_grid_rank_) GPU_FREE(d_grid_rank_);
    if (d_rho_send_) GPU_FREE(d_rho_send_);
    if (d_rho_recv_) GPU_FREE(d_rho_recv_);
}

// Allocates and zero-initializes the full fine-grid density accumulator
// `d_rho_band_` from `rmg_device_pool` (1 component collinear, 4 noncollinear).
void ProlongGpuBatch::begin_accumulation(bool noncollinear, GpuStreamT stream) {
    noncollinear_ = noncollinear;
    int factor = noncollinear_ ? 4 : 1;
    size_t elems = static_cast<size_t>(factor) * fnx_ * fny_ * std::max(1, band_nz_);
    rmg_device_pool->malloc(&d_rho_band_, elems);
    GPU_MEMSET_ASYNC(d_rho_band_, 0, elems * sizeof(double), stream);
}
// ============================================================================
// ProlongGpuBatch::accumulate_kpoint
// ============================================================================
// Prolongates `num_states` coarse orbitals (`d_psi_up`, and `d_psi_dn` when
// `noncollinear_ == true`) in chunks of states onto the fine grid (see
// rmg_gpu_mem::prolong_state_chunk),
// optionally renormalizes each prolonged state on the fine grid, and
// accumulates their occupation-weighted squared moduli into `d_rho_band_`.
// ============================================================================
void ProlongGpuBatch::accumulate_kpoint(
    const void *d_psi_up, const void *d_psi_dn,
    const double *d_occ, int num_states,
    double kweight, double dv_fine,
    bool renormalize, bool is_complex,
    ProlongPrecision precision,
    GridHalo3D input_halo, GpuStreamT stream)
{
    if (num_states <= 0 || band_nz_ <= 0) return;

    const size_t elem_bytes = (precision == ProlongPrecision::FP32)
        ? (is_complex ? sizeof(GpuFloatComplex) : sizeof(float))
        : (is_complex ? sizeof(GpuDoubleComplex) : sizeof(double));

    const int pad_nx = cnx_ + 2 * halo_c_;
    const int pad_ny = cny_ + 2 * halo_c_;
    const int pad_nz = cnz_ + 2 * halo_c_;

    const size_t in_vol = static_cast<size_t>(cnx_ + 2 * input_halo.hx)
                        * (cny_ + 2 * input_halo.hy)
                        * (cnz_ + 2 * input_halo.hz);
    const size_t pad_vol  = static_cast<size_t>(pad_nx) * pad_ny * pad_nz;
    const size_t tx_vol   = static_cast<size_t>(fnx_) * pad_ny * pad_nz;
    const size_t txy_vol  = static_cast<size_t>(fnx_) * fny_ * pad_nz;
    const size_t fine_vol = static_cast<size_t>(fnx_) * fny_ * fnz_;
    const size_t max_stage_vol = std::max({pad_vol, tx_vol, txy_vol, fine_vol});

    // States per launch: enough to give each launch about 32M fine-grid points, at most 8
    // (rmg_gpu_mem::prolong_state_chunk). Large fine grids use one state at a time, which keeps the
    // scratch at two (three noncollinear) fine grids instead of up to eight times that.
    const int state_chunk = rmg_gpu_mem::prolong_state_chunk(num_states, fine_vol);
    const size_t buf_b_doubles = (static_cast<size_t>(state_chunk) * max_stage_vol * elem_bytes + sizeof(double) - 1) / sizeof(double);
    const size_t fine_doubles  = buf_b_doubles;

    double *pool_tmp_xy = nullptr;
    double *pool_fine_up = nullptr;
    double *pool_fine_dn = nullptr;
    double *pool_norm_sq = nullptr;

    const int threads = 256;
    auto launch_1d = [&](size_t elems) {
        return static_cast<int>((elems + threads - 1) / threads);
    };
    const int norm_blocks = renormalize ? std::min(256, std::max(1, launch_1d(fine_vol))) : 0;

    // Push temporary prolongation scratch buffers onto rmg_device_pool (LIFO).
    rmg_device_pool->malloc(&pool_tmp_xy, buf_b_doubles);
    rmg_device_pool->malloc(&pool_fine_up, fine_doubles);
    if (noncollinear_) {
        rmg_device_pool->malloc(&pool_fine_dn, fine_doubles);
    }
    if (renormalize) {
        rmg_device_pool->malloc(&pool_norm_sq, static_cast<size_t>(state_chunk) * (norm_blocks + 1));
    }

    // Dispatches the lattice-specific prolongation pipeline for one spinor component.
    auto prolong_component = [&](auto dummy_t, auto dummy_real, const void *src_ptr, void *dst_fine, int cur_n) {
        using T = decltype(dummy_t);
        using RealT = decltype(dummy_real);

        if (lattice_ == ProlongLattice::LATTICE_HEXAGONAL ||
            lattice_ == ProlongLattice::LATTICE_HEXAGONAL2) {
            bool is_hex2 = (lattice_ == ProlongLattice::LATTICE_HEXAGONAL2);
            GPU_LAUNCH((pack_padded_coarse_kernel<T>), launch_1d(cur_n * pad_vol), threads, 0, stream, static_cast<const T *>(src_ptr), static_cast<T *>(dst_fine),
                cur_n, cnx_, cny_, cnz_, input_halo.hx, input_halo.hy, input_halo.hz, halo_c_);
            GPU_LAUNCH((prolong_hex_xy_kernel<T, RealT>), launch_1d(cur_n * txy_vol), threads, 0, stream, static_cast<const T *>(dst_fine), reinterpret_cast<T *>(pool_tmp_xy),
                d_w1d_, order_, is_hex2, cur_n, fnx_, fny_, pad_nx, pad_ny, pad_nz, halo_c_);
            GPU_LAUNCH((prolong_z_kernel<T, RealT>), launch_1d(cur_n * fine_vol), threads, 0, stream, reinterpret_cast<const T *>(pool_tmp_xy), static_cast<T *>(dst_fine),
                d_w1d_, order_, cur_n, fnx_, fny_, fnz_, pad_nz, halo_c_);
        } else if (lattice_ == ProlongLattice::LATTICE_CUBIC_BC ||
                   lattice_ == ProlongLattice::LATTICE_CUBIC_FC) {
            bool is_fcc = (lattice_ == ProlongLattice::LATTICE_CUBIC_FC);
            GPU_LAUNCH((pack_padded_coarse_kernel<T>), launch_1d(cur_n * pad_vol), threads, 0, stream, static_cast<const T *>(src_ptr), reinterpret_cast<T *>(pool_tmp_xy),
                cur_n, cnx_, cny_, cnz_, input_halo.hx, input_halo.hy, input_halo.hz, halo_c_);
            GPU_LAUNCH((prolong_bcc_fcc_kernel<T, RealT>), launch_1d(cur_n * fine_vol), threads, 0, stream, reinterpret_cast<const T *>(pool_tmp_xy), static_cast<T *>(dst_fine),
                d_w1d_, order_, is_fcc, cur_n, fnx_, fny_, fnz_, pad_nx, pad_ny, pad_nz, halo_c_);
        } else {
            GPU_LAUNCH((pack_padded_coarse_kernel<T>), launch_1d(cur_n * pad_vol), threads, 0, stream, static_cast<const T *>(src_ptr), reinterpret_cast<T *>(pool_tmp_xy),
                cur_n, cnx_, cny_, cnz_, input_halo.hx, input_halo.hy, input_halo.hz, halo_c_);
            GPU_LAUNCH((prolong_x_kernel<T, RealT>), launch_1d(cur_n * tx_vol), threads, 0, stream, reinterpret_cast<const T *>(pool_tmp_xy), static_cast<T *>(dst_fine),
                d_w1d_, order_, cur_n, fnx_, pad_nx, pad_ny, pad_nz, halo_c_);
            GPU_LAUNCH((prolong_y_kernel<T, RealT>), launch_1d(cur_n * txy_vol), threads, 0, stream, static_cast<const T *>(dst_fine), reinterpret_cast<T *>(pool_tmp_xy),
                d_w1d_, order_, cur_n, fnx_, fny_, pad_ny, pad_nz, halo_c_);
            GPU_LAUNCH((prolong_z_kernel<T, RealT>), launch_1d(cur_n * fine_vol), threads, 0, stream, reinterpret_cast<const T *>(pool_tmp_xy), static_cast<T *>(dst_fine),
                d_w1d_, order_, cur_n, fnx_, fny_, fnz_, pad_nz, halo_c_);
        }
    };

    // Loops over state chunks, prolongates spinors, computes optional fine-grid
    // norms, and accumulates weighted density into `d_rho_band_`.
    auto dispatch = [&](auto dummy_t, auto dummy_real) {
        using T = decltype(dummy_t);

        for (int s0 = 0; s0 < num_states; s0 += state_chunk) {
            const int cur_n = std::min(state_chunk, num_states - s0);
            const size_t in_byte_off = static_cast<size_t>(s0) * in_vol * elem_bytes;

            const void *up_ptr = static_cast<const char *>(d_psi_up) + in_byte_off;
            const void *dn_ptr = d_psi_dn ? (static_cast<const char *>(d_psi_dn) + in_byte_off) : nullptr;

            prolong_component(dummy_t, dummy_real, up_ptr, pool_fine_up, cur_n);
            if (noncollinear_ && dn_ptr) {
                prolong_component(dummy_t, dummy_real, dn_ptr, pool_fine_dn, cur_n);
            }

            double *d_norm_final = renormalize ? (pool_norm_sq + static_cast<size_t>(cur_n) * norm_blocks) : nullptr;
            if (renormalize) {
                dim3 grd_norm(norm_blocks, cur_n, 1);
                GPU_LAUNCH((fine_norm_sq_kernel<T>), grd_norm, threads, 0, stream, reinterpret_cast<const T *>(pool_fine_up), reinterpret_cast<const T *>(pool_fine_dn),
                    pool_norm_sq, cur_n, fine_vol, noncollinear_);
                GPU_LAUNCH((finalize_norm_sq_kernel), cur_n, threads, 0, stream, pool_norm_sq, d_norm_final, cur_n, norm_blocks);
            }

            GPU_LAUNCH((fine_accum_density_kernel<T>), launch_1d(fine_vol), threads, 0, stream, reinterpret_cast<const T *>(pool_fine_up), reinterpret_cast<const T *>(pool_fine_dn),
                d_occ + s0, d_norm_final, d_rho_band_,
                cur_n, fine_vol, kweight, dv_fine, renormalize, noncollinear_);
        }
    };

    if (precision == ProlongPrecision::FP32) {
        if (is_complex) dispatch(GpuFloatComplex{}, float{});
        else            dispatch(float{}, float{});
    } else {
        if (is_complex) dispatch(GpuDoubleComplex{}, double{});
        else            dispatch(double{}, double{});
    }

    // Pop temporary scratch buffers in strict reverse LIFO order.
    if (renormalize)   rmg_device_pool->free(pool_norm_sq);
    if (noncollinear_) rmg_device_pool->free(pool_fine_dn);
    rmg_device_pool->free(pool_fine_up);
    rmg_device_pool->free(pool_tmp_xy);
}
// ============================================================================
// ProlongGpuBatch::finalize_and_scatter
// ============================================================================
// Packs the full-grid accumulated density `d_rho_band_` into per-rank fine
// domain buckets (`d_rho_send_`) and reduces/scatters across `grid_comm_` via
// `MPI_Reduce_scatter_block` (using GPU-aware MPI or host-staged fallback)
// into this rank's local fine-grid sub-box `d_rho_sub`.
// ============================================================================
void ProlongGpuBatch::finalize_and_scatter(
    double *d_rho_sub, bool add_to_existing_rho, GpuStreamT stream)
{
    const int factor = noncollinear_ ? 4 : 1;
    const int chunk = static_cast<int>(factor * bucket_stride_);
    const size_t send_elems = static_cast<size_t>(n_ranks_) * chunk;
    GPU_MEMSET_ASYNC(d_rho_send_, 0, send_elems * sizeof(double), stream);

    // Scatter full-grid density voxels into per-rank contiguous send buckets.
    size_t fine_vol = static_cast<size_t>(fnx_) * fny_ * fnz_;
    if (fine_vol > 0) {
        int threads = 256;
        int blocks = static_cast<int>((fine_vol + threads - 1) / threads);
        GPU_LAUNCH((pack_scatter_buckets_kernel), blocks, threads, 0, stream, d_rho_band_, d_rho_send_, fnx_, fny_, fnz_,
            pey_, pez_, factor, bucket_stride_,
            d_map_x_, d_map_y_, d_map_z_, d_grid_rank_);
    }

    if (use_gpu_aware_mpi_) {
        // Direct device-to-device MPI_Reduce_scatter_block across spatial ranks.
        GPU_STREAM_SYNC(stream);
        MPI_Reduce_scatter_block(d_rho_send_, d_rho_recv_, chunk, MPI_DOUBLE, MPI_SUM, grid_comm_);
        if (add_to_existing_rho) {
            int threads = 256;
            int blocks = static_cast<int>((chunk + threads - 1) / threads);
            GPU_LAUNCH((add_reduced_buckets_kernel), blocks, threads, 0, stream, d_rho_recv_, d_rho_sub, chunk);
        } else {
            GPU_MEMCPY_ASYNC(d_rho_sub, d_rho_recv_, static_cast<size_t>(chunk) * sizeof(double), GPU_MEMCPY_D2D, stream);
        }
        GPU_STREAM_SYNC(stream);
    } else {

        // Host-staged fallback when GPU-aware MPI is disabled: copy buckets to
        // host, execute MPI_Reduce_scatter_block, and upload reduced sub-box.
        h_rho_send_.resize(send_elems);
        h_rho_recv_.resize(chunk);
        GPU_MEMCPY_ASYNC(h_rho_send_.data(), d_rho_send_, send_elems * sizeof(double), GPU_MEMCPY_D2H, stream);
        GPU_STREAM_SYNC(stream);
        MPI_Reduce_scatter_block(h_rho_send_.data(), h_rho_recv_.data(), chunk, MPI_DOUBLE, MPI_SUM, grid_comm_);
        double *recv_target = add_to_existing_rho ? d_rho_recv_ : d_rho_sub;
        GPU_MEMCPY_ASYNC(recv_target, h_rho_recv_.data(), chunk * sizeof(double), GPU_MEMCPY_H2D, stream);
        if (add_to_existing_rho) {
            int threads = 256;
            int blocks = static_cast<int>((chunk + threads - 1) / threads);
            GPU_LAUNCH((add_reduced_buckets_kernel), blocks, threads, 0, stream, d_rho_recv_, d_rho_sub, chunk);
        }
        GPU_STREAM_SYNC(stream);
    }
}

// Releases `d_rho_band_` back to `rmg_device_pool` at the end of `GetNewRhoGpu`
// (completing the strict reverse LIFO pool pop sequence).
void ProlongGpuBatch::release_accumulation_buffers() {
    if (d_rho_band_) {
        rmg_device_pool->free(d_rho_band_);
        d_rho_band_ = nullptr;
    }
}

} // namespace rmg
#endif

