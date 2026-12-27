#pragma once

#include "xplatform.h"
#include "chebyshev_rmmdiis.hpp"
#include "custom_stencils.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <vector>
#include "rmgtypedefs.h"

// ============================================================================
// rayleigh_diis_helpers.hpp
// ============================================================================
// GPU device kernels and host launchers for Rayleigh quotient eigenvalue
// updates and RMM-DIIS history operations in RMGDFT's GPU RMM-DIIS multigrid
// eigensolver and preconditioner port (`MgEigState` / `RmmDiis`), supporting
// both collinear (`nspin = 1`) and noncollinear spinor (`nspin = 2`) states:
//   1. Exact FP64 inner products (`batched_psi_res_dot_kernel`,
//      `batched_psi_vnl_dot_kernel`) between canonical wavefunctions (`WaveT`)
//      and reduced-precision residuals or nonlocal potentials.
//   2. Local-only smoother shift computation (`launch_compute_local_smoother_shifts`)
//      and damped Rayleigh quotient eigenvalue updates (`launch_exact_rayleigh_update`).
//   3. RMM-DIIS trial state snapshot (`copy_interior_field_kernel`), optimal
//      history linear combination (`combine_diis_history_kernel`), and
//      residual Gram matrix assembly (`compute_diis_gram_matrix`).
// ============================================================================

// Promotes real or complex scalars (both `Complex<T>` and `std::complex<T>`)
// to `Complex<double>` on device for FP64 inner-product accumulation.
HIP_DEVICE inline Complex<double> rayleigh_to_complex64(float x) {
    return Complex<double>(static_cast<double>(x), 0.0);
}

HIP_DEVICE inline Complex<double> rayleigh_to_complex64(double x) {
    return Complex<double>(x, 0.0);
}

template <typename T>
HIP_DEVICE inline Complex<double> rayleigh_to_complex64(const Complex<T> &x) {
    return Complex<double>(static_cast<double>(x.real()),
                           static_cast<double>(x.imag()));
}

template <typename T,
          typename std::enable_if<
              !std::is_same<Complex<T>, std::complex<T>>::value, int>::type = 0>
HIP_DEVICE inline Complex<double>
rayleigh_to_complex64(const std::complex<T> &x) {
    const T *parts = reinterpret_cast<const T *>(&x);
    return Complex<double>(static_cast<double>(parts[0]),
                           static_cast<double>(parts[1]));
}

// Converts a `Complex<double>` value into target device scalar/complex type `OutT`.
template <typename OutT>
HIP_DEVICE inline OutT rayleigh_cast_from_complex64(const Complex<double> &v) {
    if constexpr (std::is_same<OutT, Complex<float>>::value) {
        return Complex<float>(static_cast<float>(v.real()),
                              static_cast<float>(v.imag()));
    } else if constexpr (std::is_same<OutT, Complex<double>>::value) {
        return v;
    } else if constexpr (std::is_same<OutT, std::complex<float>>::value) {
        std::complex<float> out;
        float *parts = reinterpret_cast<float *>(&out);
        parts[0] = static_cast<float>(v.real());
        parts[1] = static_cast<float>(v.imag());
        return out;
    } else if constexpr (std::is_same<OutT, std::complex<double>>::value) {
        std::complex<double> out;
        double *parts = reinterpret_cast<double *>(&out);
        parts[0] = v.real();
        parts[1] = v.imag();
        return out;
    } else {
        return static_cast<OutT>(v.real());
    }
}

// ============================================================================
// batched_psi_res_dot_kernel
// ============================================================================
// Exact FP64 inner product Re<psi | r> using WaveT psi and FP32 residual r_32
// across all `nspin` spinor components and interior grid points of each state
// `b`, writing per-block partial sums into `block_partials`.
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void batched_psi_res_dot_kernel(
    const WaveT *HIP_RESTRICT psi,
    const typename PrecisionTraits<WaveT>::LowT *HIP_RESTRICT r_32,
    double *HIP_RESTRICT block_partials, int Nx, int Ny, int Nz, int Gx, int Gy,
    int Gz, int nspin = 1) {
    int b = static_cast<int>(blockIdx.y);
    int tid = static_cast<int>(threadIdx.x);

    size_t plane_stride = static_cast<size_t>(Gy) * static_cast<size_t>(Gz);
    size_t state_stride = static_cast<size_t>(Gx) * plane_stride;
    size_t spinor_stride = static_cast<size_t>(nspin) * state_stride;

    const WaveT *pb = psi + static_cast<size_t>(b) * spinor_stride;
    const auto *rb = r_32 + static_cast<size_t>(b) * spinor_stride;

    double local_dot = 0.0;
    int inner_vol = Nx * Ny * Nz;
    int total_inner = nspin * inner_vol;

    for (int idx =
             static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) + tid;
         idx < total_inner;
         idx += static_cast<int>(gridDim.x) * static_cast<int>(blockDim.x)) {
        int spin = idx / inner_vol;
        int rem = idx % inner_vol;
        int iz = rem % Nz;
        int tmp = rem / Nz;
        int iy = tmp % Ny;
        int ix = tmp / Ny;

        size_t g_idx =
            static_cast<size_t>(spin) * state_stride +
            (static_cast<size_t>(ix + HaloRadius) * static_cast<size_t>(Gy) +
             static_cast<size_t>(iy + HaloRadius)) *
                static_cast<size_t>(Gz) +
            static_cast<size_t>(iz + HaloRadius);

        Complex<double> pv = rayleigh_to_complex64(pb[g_idx]);
        Complex<double> rv = rayleigh_to_complex64(rb[g_idx]);
        local_dot += pv.real() * rv.real() + pv.imag() * rv.imag();
    }

    GPU_SHARED_ARRAY(double, sdata, 256);
    sdata[tid] = local_dot;
    __syncthreads();

    for (int s = 128; s > 0; s >>= 1) {
        if (tid < s)
            sdata[tid] += sdata[tid + s];
        __syncthreads();
    }

    if (tid == 0) {
        size_t out_idx =
            static_cast<size_t>(b) * static_cast<size_t>(gridDim.x) +
            static_cast<size_t>(blockIdx.x);
        block_partials[out_idx] = sdata[0];
    }
}
// ============================================================================
// batched_psi_vnl_dot_kernel
// ============================================================================
// Exact FP64 inner product Re<psi | V_nl * psi> to compute local-only shift
// eig_loc = eig - vel * Re<psi | V_nl * psi> across all `nspin` components
// and interior voxels of each state `b`.
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void batched_psi_vnl_dot_kernel(const WaveT *HIP_RESTRICT psi,
                                           const WaveT *HIP_RESTRICT vnl,
                                           double *HIP_RESTRICT block_partials,
                                           int Nx, int Ny, int Nz, int Gx,
                                           int Gy, int Gz, int nspin = 1) {
    int b = static_cast<int>(blockIdx.y);
    int tid = static_cast<int>(threadIdx.x);

    size_t plane_stride = static_cast<size_t>(Gy) * static_cast<size_t>(Gz);
    size_t state_stride = static_cast<size_t>(Gx) * plane_stride;
    size_t spinor_stride = static_cast<size_t>(nspin) * state_stride;

    const WaveT *pb = psi + static_cast<size_t>(b) * spinor_stride;
    const WaveT *vnb = vnl + static_cast<size_t>(b) * spinor_stride;

    double local_dot = 0.0;
    int inner_vol = Nx * Ny * Nz;
    int total_inner = nspin * inner_vol;

    for (int idx =
             static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) + tid;
         idx < total_inner;
         idx += static_cast<int>(gridDim.x) * static_cast<int>(blockDim.x)) {
        int spin = idx / inner_vol;
        int rem = idx % inner_vol;
        int iz = rem % Nz;
        int tmp = rem / Nz;
        int iy = tmp % Ny;
        int ix = tmp / Ny;

        size_t g_idx =
            static_cast<size_t>(spin) * state_stride +
            (static_cast<size_t>(ix + HaloRadius) * static_cast<size_t>(Gy) +
             static_cast<size_t>(iy + HaloRadius)) *
                static_cast<size_t>(Gz) +
            static_cast<size_t>(iz + HaloRadius);

        Complex<double> pv = rayleigh_to_complex64(pb[g_idx]);
        Complex<double> vnv = rayleigh_to_complex64(vnb[g_idx]);
        local_dot += pv.real() * vnv.real() + pv.imag() * vnv.imag();
    }

    GPU_SHARED_ARRAY(double, sdata, 256);
    sdata[tid] = local_dot;
    __syncthreads();

    for (int s = 128; s > 0; s >>= 1) {
        if (tid < s)
            sdata[tid] += sdata[tid + s];
        __syncthreads();
    }

    if (tid == 0) {
        size_t out_idx =
            static_cast<size_t>(b) * static_cast<size_t>(gridDim.x) +
            static_cast<size_t>(blockIdx.x);
        block_partials[out_idx] = sdata[0];
    }
}

// ============================================================================
// launch_compute_local_smoother_shifts
// ============================================================================
// Computes local-only smoother eigenvalues eig_loc[b] = eig[b] - vel *
// Re<psi[b] | V_nl * psi[b]> so the local Chebyshev operator (T_kin + V_loc -
// eig_loc) has zero expectation on the target state.
// ============================================================================
template <typename WaveT, int HaloRadius>
inline void launch_compute_local_smoother_shifts(
    const WaveT *d_psi, const WaveT *d_vnl, double *d_dot_partials,
    const std::vector<float> &h_eig_32, float *d_eig_loc_32, double vel,
    int my_band_states, int Nx, int Ny, int Nz, int Gx, int Gy, int Gz,
    int num_blocks = 256, gpuStream_t stream = nullptr, int nspin = 1) {
    if (my_band_states <= 0)
        return;

    dim3 threads(256, 1, 1);
    dim3 blocks(static_cast<unsigned int>(num_blocks),
                static_cast<unsigned int>(my_band_states), 1);

    GPU_LAUNCH((batched_psi_vnl_dot_kernel<WaveT, HaloRadius>), blocks, threads, 0, stream, d_psi, d_vnl, d_dot_partials, Nx, Ny,
                                         Nz, Gx, Gy, Gz, nspin);

    size_t total_partials =
        static_cast<size_t>(my_band_states) * static_cast<size_t>(num_blocks);
    std::vector<double> h_partials(total_partials);
    (void)gpuMemcpyAsync(h_partials.data(), d_dot_partials,
                         total_partials * sizeof(double), gpuMemcpyDeviceToHost,
                         stream);
    (void)gpuStreamSynchronize(stream);

    double scale_vol = (vel > 0.0) ? vel : 1.0;
    std::vector<float> h_eig_loc(static_cast<size_t>(my_band_states), 0.0f);

    for (int b = 0; b < my_band_states; ++b) {
        size_t ub = static_cast<size_t>(b);
        double vnl_dot = 0.0;
        size_t base = ub * static_cast<size_t>(num_blocks);
        for (int blk = 0; blk < num_blocks; ++blk) {
            vnl_dot += h_partials.at(base + static_cast<size_t>(blk));
        }
        double eig_loc =
            static_cast<double>(h_eig_32.at(ub)) - scale_vol * vnl_dot;
        h_eig_loc.at(ub) = static_cast<float>(eig_loc);
    }

    (void)gpuMemcpyAsync(d_eig_loc_32, h_eig_loc.data(),
                         static_cast<size_t>(my_band_states) * sizeof(float),
                         gpuMemcpyHostToDevice, stream);
    // The source is a local host vector: wait for the copy before it goes out of scope.
    (void)gpuStreamSynchronize(stream);
}
// ============================================================================
// launch_exact_rayleigh_update
// ============================================================================
// Updates eigenvalues using exact full-Hamiltonian Rayleigh quotient:
//   eig_new = eig_old - beta_mix * clamp(vel * Re<psi | r>, -max_step,
//   max_step)
// Since r = eig_old * psi - H * psi, we have vel * Re<psi | r> = eig_old -
// <psi | H | psi>, so subtracting beta_mix * vel * Re<psi | r> damps each
// band's eigenvalue toward its exact Rayleigh quotient expectation value and
// synchronizes both FP32 (`d_eig_32`) and canonical (`d_eig_wave`) device buffers.
// ============================================================================
template <typename WaveT, int HaloRadius>
inline void launch_exact_rayleigh_update(
    const WaveT *d_psi, const typename PrecisionTraits<WaveT>::LowT *d_r_32,
    double *d_dot_partials,
    std::vector<typename PrecisionTraits<WaveT>::RealT> &h_eig_wave,
    std::vector<float> &h_eig_32,
    typename PrecisionTraits<WaveT>::RealT *d_eig_wave, float *d_eig_32,
    double beta_mix, double max_step, double vel, int my_band_states, int Nx,
    int Ny, int Nz, int Gx, int Gy, int Gz, int num_blocks = 256,
    gpuStream_t stream = nullptr, int nspin = 1) {
    if (my_band_states <= 0 || beta_mix == 0.0)
        return;
    using RealT = typename PrecisionTraits<WaveT>::RealT;

    dim3 threads(256, 1, 1);
    dim3 blocks(static_cast<unsigned int>(num_blocks),
                static_cast<unsigned int>(my_band_states), 1);

    GPU_LAUNCH((batched_psi_res_dot_kernel<WaveT, HaloRadius>), blocks, threads, 0, stream, d_psi, d_r_32, d_dot_partials, Nx, Ny,
                                         Nz, Gx, Gy, Gz, nspin);

    size_t total_partials =
        static_cast<size_t>(my_band_states) * static_cast<size_t>(num_blocks);
    std::vector<double> h_partials(total_partials);
    (void)gpuMemcpyAsync(h_partials.data(), d_dot_partials,
                         total_partials * sizeof(double), gpuMemcpyDeviceToHost,
                         stream);
    (void)gpuStreamSynchronize(stream);

    double scale_vol = (vel > 0.0) ? vel : 1.0;

    for (int b = 0; b < my_band_states; ++b) {
        size_t ub = static_cast<size_t>(b);
        double dot_val = 0.0;
        size_t base = ub * static_cast<size_t>(num_blocks);
        for (int blk = 0; blk < num_blocks; ++blk) {
            dot_val += h_partials.at(base + static_cast<size_t>(blk));
        }
        double delta_eps =
            std::clamp(-scale_vol * dot_val, -max_step, max_step);
        double updated =
            static_cast<double>(h_eig_wave.at(ub)) + beta_mix * delta_eps;
        h_eig_wave.at(ub) = static_cast<RealT>(updated);
        h_eig_32.at(ub) = static_cast<float>(updated);
    }
    static bool printed_initial_eigs = false;
#if 0
    if (!printed_initial_eigs) {
        printed_initial_eigs = true;
        int world_rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
        for (int b = 0; b < my_band_states; ++b) {
            size_t ub = static_cast< size_t >(b);
            double dot_val = 0.0;
            size_t base = ub * static_cast< size_t >(num_blocks);
            for (int blk = 0; blk < num_blocks; ++blk) {
                dot_val += h_partials.at(base + static_cast< size_t >(blk));
            }
            double eig_in     = static_cast< double >(h_eig_wave.at(ub));
            double rayleigh_H = eig_in - scale_vol * dot_val;
            printf("[GPU-EIG-FIRST] rank=%d b=%d: eig_in=%.10f, rayleigh_H=%.10f, diff=%.3e\n",
                         world_rank, b, eig_in, rayleigh_H, rayleigh_H - eig_in);
        }
        fflush(NULL);
    }
#endif

    (void)gpuMemcpyAsync(d_eig_32, h_eig_32.data(),
                         static_cast<size_t>(my_band_states) * sizeof(float),
                         gpuMemcpyHostToDevice, stream);
    if (d_eig_wave != nullptr && reinterpret_cast<const void *>(d_eig_wave) !=
                                     reinterpret_cast<const void *>(d_eig_32)) {
        (void)gpuMemcpyAsync(d_eig_wave, h_eig_wave.data(),
                             static_cast<size_t>(my_band_states) *
                                 sizeof(RealT),
                             gpuMemcpyHostToDevice, stream);
    }
}
// ============================================================================
// copy_interior_field_kernel
// ============================================================================
// Copies interior grid points `[Nx, Ny, Nz]` of all states (or `my_states *
// nspin` spinor components) from `src` to `dst` within ghost-padded buffers
// `[Gx, Gy, Gz]`, leaving halo layers untouched.
// ============================================================================
template <typename FieldT, int HaloRadius>
HIP_GLOBAL void copy_interior_field_kernel(const FieldT *HIP_RESTRICT src,
                                           FieldT *HIP_RESTRICT dst, int Nx,
                                           int Ny, int Nz, int Gx, int Gy,
                                           int Gz) {
    int iz = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int iy = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int ix = static_cast<int>(blockIdx.z) % Nx;
    int b = static_cast<int>(blockIdx.z) / Nx;
    if (iz >= Nz || iy >= Ny)
        return;
    size_t plane_stride = static_cast<size_t>(Gy) * static_cast<size_t>(Gz);
    size_t state_stride = static_cast<size_t>(Gx) * plane_stride;
    size_t idx =
        static_cast<size_t>(b) * state_stride +
        (static_cast<size_t>(ix + HaloRadius) * static_cast<size_t>(Gy) +
         static_cast<size_t>(iy + HaloRadius)) *
            static_cast<size_t>(Gz) +
        static_cast<size_t>(iz + HaloRadius);
    dst[idx] = src[idx];
}

// ============================================================================
// combine_diis_history_kernel
// ============================================================================
// Forms the optimal RMM-DIIS linear combination of stored trial wavefunctions
// for each state `b` (and all `nspin` spinor components) on interior grid
// points using FP64 accumulation:
//     dst[b, spin, r] = sum_{m = 0}^{hist_len - 1} coeffs[b, m] * hist_ptrs[m][b, spin, r]
// Expects `blockIdx.z` launched over `my_band_states * nspin * Nx`.
// ============================================================================
template <typename FieldT, int HaloRadius>
HIP_GLOBAL void combine_diis_history_kernel(
    const FieldT *const *HIP_RESTRICT hist_ptrs,
    const typename PrecisionTraits<FieldT>::LowT *HIP_RESTRICT coeffs,
    FieldT *HIP_RESTRICT dst, int hist_len, int Nx, int Ny, int Nz, int Gx,
    int Gy, int Gz, int nspin = 1) {
    int iz = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int iy = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int ix = static_cast<int>(blockIdx.z) % Nx;
    int sb = static_cast<int>(blockIdx.z) / Nx; // sb = b * nspin + spin
    int b = sb / nspin;
    if (iz >= Nz || iy >= Ny)
        return;
    size_t plane_stride = static_cast<size_t>(Gy) * static_cast<size_t>(Gz);
    size_t state_stride = static_cast<size_t>(Gx) * plane_stride;
    size_t idx =
        static_cast<size_t>(sb) * state_stride +
        (static_cast<size_t>(ix + HaloRadius) * static_cast<size_t>(Gy) +
         static_cast<size_t>(iy + HaloRadius)) *
            static_cast<size_t>(Gz) +
        static_cast<size_t>(iz + HaloRadius);
    Complex<double> acc{0.0, 0.0};
    for (int m = 0; m < hist_len; ++m) {
        Complex<double> cm = rayleigh_to_complex64(
            coeffs[static_cast<size_t>(b * hist_len + m)]);
        Complex<double> vm = rayleigh_to_complex64(hist_ptrs[m][idx]);
        acc += cm * vm;
    }
    dst[idx] = rayleigh_cast_from_complex64<FieldT>(acc);
}

// ============================================================================
// compute_diis_gram_matrix
// ============================================================================
// Computes the `hist_len x hist_len` (for `hist_len` in {2, 3}) Hermitian
// residual overlap matrix G_{ij} = <d_hist_r[i] | d_hist_r[j]> summed over all
// `nspin` spinor components for each band `b`.
// ============================================================================
template <typename LowT, int HaloRadius>
inline std::vector<std::vector<std::complex<double>>>
compute_diis_gram_matrix(const std::array<LowT *, 3> &d_hist_r, int hist_len,
                         Complex<double> *d_dot_partials,
                         int my_band_states, int Nx, int Ny, int Nz, int Gx,
                         int Gy, int Gz, int num_blocks = 256,
                         gpuStream_t stream = nullptr, int nspin = 1) {
    std::vector<std::vector<std::complex<double>>> grams(
        static_cast<size_t>(my_band_states),
        std::vector<std::complex<double>>(
            static_cast<size_t>(hist_len * hist_len),
            std::complex<double>(0.0, 0.0)));
    if (my_band_states <= 0 || hist_len <= 1)
        return grams;
    auto full_m3 = compute_batched_gram_m3<LowT, HaloRadius>(
        d_hist_r.at(0), d_hist_r.at(hist_len > 1 ? 1 : 0),
        d_hist_r.at(hist_len > 2 ? 2 : 0),
        d_dot_partials, my_band_states,
        Nx, Ny, Nz, Gx, Gy, Gz, num_blocks, stream, nspin);
    for (int b = 0; b < my_band_states; ++b) {
        size_t ub = static_cast<size_t>(b);
        for (int i = 0; i < hist_len; ++i) {
            for (int j = 0; j < hist_len; ++j) {
                const auto &val =
                    full_m3.at(ub).at(static_cast<size_t>(i * 3 + j));
                grams.at(ub).at(static_cast<size_t>(i * hist_len + j)) =
                    std::complex<double>(val.real(), val.imag());
            }
        }
    }
    return grams;
}

