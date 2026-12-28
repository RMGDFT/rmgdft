#pragma once

#include "gpu_launch.h"
#include "chebyshev_rmmdiis.hpp"
#include "custom_stencils.hpp"
#include "periodic_halo.hpp"
#include "rayleigh_diis_helpers.hpp"

#include <cmath>
#include <complex>
#include <vector>

// ============================================================================
// mg_smoother_gpu.hpp
// ============================================================================
// GPU port of RMGDFT's CPU fine-grid Chebyshev polynomial smoother with
// Jacobi diagonal preconditioning and Rayleigh eigenvalue updates
// (`mg_smoother.cpp` / `MgEigState`), supporting both collinear (`nspin = 1`)
// and noncollinear spinor (`nspin = 2`) states.
// ============================================================================

// ============================================================================
// launch_eval_full_residual_wave
// ============================================================================
// Evaluates the full Kohn-Sham residual in canonical precision (`WaveT`):
//   - Collinear (`nspin == 1`):
//       r_wave = eig_wave * u - (T_k + V_loc) u - vnl
//   - Noncollinear (`nspin == 2`):
//       Applies the 2x2 Hermitian local potential [V_uu, V_ud; conj(V_ud), V_dd]
//       across spin-up and spin-down components of each state.
// Simultaneously downcasts `r_wave` into `d_r_32` (`LowT`).
// ============================================================================
template <typename WaveT>
inline void launch_eval_full_residual_wave(
    const WaveT *d_u, const WaveT *d_vnl,
    const typename PrecisionTraits<WaveT>::RealT *d_vloc_wave,
    const typename PrecisionTraits<WaveT>::RealT *d_eig_wave, WaveT *d_r_wave,
    typename PrecisionTraits<WaveT>::LowT *d_r_32, int my_states, int Nx,
    int Ny, int Nz, int Gx, int Gy, int Gz,
    const std::vector<StencilTap<std::complex<double>>> &fine_taps,
    gpuStream_t stream = nullptr, int nspin = 1) {
    if constexpr (std::is_same_v<WaveT, std::complex<float>> ||
                  std::is_same_v<WaveT, std::complex<double>>) {
        if (nspin == 2) {
            launch_fine_residual_and_downcast_noncoll<WaveT>(
                d_u, d_vnl, d_vloc_wave, d_eig_wave, d_r_32, my_states, Nx, Ny,
                Nz, Gx, Gy, Gz, fine_taps, stream, d_r_wave);
            return;
        }
    }
    launch_fine_residual_and_downcast<WaveT>(
        d_u, d_vnl, d_vloc_wave, d_eig_wave, d_r_32, my_states, Nx, Ny, Nz,
        Gx, Gy, Gz, fine_taps, stream, d_r_wave);

}

// ============================================================================
// mgsmoother_init_p_wave_kernel
// ============================================================================
// Initializes the Chebyshev search direction `p_wave` on step k = 0 via local
// Jacobi diagonal preconditioning:
//   - Collinear (`nspin == 1`): D = |w0_diag - V_loc[r]|
//   - Noncollinear (`nspin == 2`): D_up = |w0_diag - V_uu[r]|,
//                                  D_dn = |w0_diag - V_dd[r]|
// Expects `blockIdx.z` launched over `my_states * nspin * Nx`.
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void mgsmoother_init_p_wave_kernel(
    WaveT *HIP_RESTRICT p_wave, const WaveT *HIP_RESTRICT r_wave,
    const typename PrecisionTraits<WaveT>::RealT *HIP_RESTRICT vloc,
    double w0_diag, int Nx, int Ny, int Nz, int Gx, int Gy, int Gz,
    int nspin = 1) {
    using RealT = typename PrecisionTraits<WaveT>::RealT;

    int iz = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int iy = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int ix = static_cast<int>(blockIdx.z) % Nx;
    int sb = static_cast<int>(blockIdx.z) / Nx; // sb = b * nspin + spin
    int spin = sb % nspin;

    if (iz >= Nz || iy >= Ny)
        return;

    size_t plane_stride = static_cast<size_t>(Gy) * static_cast<size_t>(Gz);
    size_t state_stride = static_cast<size_t>(Gx) * plane_stride;

    size_t grid_idx =
        (static_cast<size_t>(ix + HaloRadius) * static_cast<size_t>(Gy) +
         static_cast<size_t>(iy + HaloRadius)) *
            static_cast<size_t>(Gz) +
        static_cast<size_t>(iz + HaloRadius);
    size_t idx = static_cast<size_t>(sb) * state_stride + grid_idx;

    // For nspin == 2, V_uu is at component 0 and V_dd is at component 3.
    size_t vloc_comp = (nspin == 2 && spin == 1) ? 3 : 0;
    double v_diag = static_cast<double>(vloc[vloc_comp * state_stride + grid_idx]);
    double denom = fabs(w0_diag - v_diag);
    RealT dinv = (denom > 1e-12) ? static_cast<RealT>(1.0 / denom) : RealT{1};
    p_wave[idx] = r_wave[idx] * dinv;
}

// ============================================================================
// mgsmoother_update_p_wave_kernel
// ============================================================================
// Updates the three-term Chebyshev search direction `p_wave` between smoothing
// steps using Jacobi-preconditioned residual plus momentum coefficient `b_coeff`.
// Expects `blockIdx.z` launched over `my_states * nspin * Nx`.
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void mgsmoother_update_p_wave_kernel(
    WaveT *HIP_RESTRICT p_wave, const WaveT *HIP_RESTRICT r_wave,
    const typename PrecisionTraits<WaveT>::RealT *HIP_RESTRICT vloc,
    double w0_diag, double b_coeff, int Nx, int Ny, int Nz, int Gx, int Gy,
    int Gz, int nspin = 1) {
    using RealT = typename PrecisionTraits<WaveT>::RealT;

    int iz = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int iy = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int ix = static_cast<int>(blockIdx.z) % Nx;
    int sb = static_cast<int>(blockIdx.z) / Nx; // sb = b * nspin + spin
    int spin = sb % nspin;

    if (iz >= Nz || iy >= Ny)
        return;

    size_t plane_stride = static_cast<size_t>(Gy) * static_cast<size_t>(Gz);
    size_t state_stride = static_cast<size_t>(Gx) * plane_stride;

    size_t grid_idx =
        (static_cast<size_t>(ix + HaloRadius) * static_cast<size_t>(Gy) +
         static_cast<size_t>(iy + HaloRadius)) *
            static_cast<size_t>(Gz) +
        static_cast<size_t>(iz + HaloRadius);
    size_t idx = static_cast<size_t>(sb) * state_stride + grid_idx;

    size_t vloc_comp = (nspin == 2 && spin == 1) ? 3 : 0;
    double v_diag = static_cast<double>(vloc[vloc_comp * state_stride + grid_idx]);
    double denom = fabs(w0_diag - v_diag);
    RealT dinv = (denom > 1e-12) ? static_cast<RealT>(1.0 / denom) : RealT{1};
    RealT bc = static_cast<RealT>(b_coeff);
    p_wave[idx] = r_wave[idx] * dinv + p_wave[idx] * bc;
}

// ============================================================================
// mgsmoother_axpy_u_wave_kernel
// ============================================================================
// Advances the interior trial wavefunction `u_wave` along the Chebyshev search
// direction `p_wave` with step weight `a_coeff`.
// Expects `blockIdx.z` launched over `my_states * nspin * Nx`.
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void mgsmoother_axpy_u_wave_kernel(WaveT *HIP_RESTRICT u_wave,
                                              const WaveT *HIP_RESTRICT p_wave,
                                              double a_coeff, int Nx, int Ny,
                                              int Nz, int Gx, int Gy, int Gz) {
    using RealT = typename PrecisionTraits<WaveT>::RealT;

    int iz = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int iy = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int ix = static_cast<int>(blockIdx.z) % Nx;
    int sb = static_cast<int>(blockIdx.z) / Nx;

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

    u_wave[idx] += static_cast<RealT>(a_coeff) * p_wave[idx];
}
// ============================================================================
// launch_rmg_mgsmoother_gpu
// ============================================================================
// Host driver for RMGDFT's Jacobi-preconditioned Chebyshev fine-grid smoother
// (`mg_smoother.cpp`), executed batched across `my_states` (with `nspin`
// components per state: 1 for collinear, 2 for noncollinear spinors) on `stream`.
// ============================================================================
template <typename WaveT, int HALO>
inline void launch_rmg_mgsmoother_gpu(
    WaveT *d_u, const WaveT *d_vnl,
    const typename PrecisionTraits<WaveT>::RealT *d_vloc_wave,
    typename PrecisionTraits<WaveT>::RealT *d_eig_wave, float *d_eig_32,
    std::vector<typename PrecisionTraits<WaveT>::RealT> &h_eig_wave,
    std::vector<float> &h_eig_32, WaveT *d_r_wave, WaveT *d_p_wave,
    typename PrecisionTraits<WaveT>::LowT *d_r_32, double *d_norm_partials,
    typename PrecisionTraits<WaveT>::RealT *d_inv_norms,
    const std::vector<StencilTap<std::complex<double>>> &fine_taps, float lmin,
    float lmax, int order, int my_states, int Nx, int Ny, int Nz, int Gx,
    int Gy, int Gz, double vel, bool periodic, double eig_mix_fraction = 0.7,
    double eig_max_step = 0.25, gpuStream_t stream = nullptr,
    bool print_diag = false, int nspin = 1) {
    (void)print_diag;
    if (my_states <= 0)
        return;
    constexpr int DOT_BLOCKS = 256;
    const int total_spin_grids = my_states * nspin;

    const double theta =
        0.5 * (static_cast<double>(lmax) + static_cast<double>(lmin));
    const double delta =
        0.5 * (static_cast<double>(lmax) - static_cast<double>(lmin));
    const double sigma = (std::abs(delta) > 1e-12) ? (theta / delta) : 1.0;

    double w0_diag = 0.0;
    for (const auto &tap : fine_taps) {
        if (tap.dx == 0 && tap.dy == 0 && tap.dz == 0) {
            w0_diag += tap.weight.real();
        }
    }
    if (std::abs(w0_diag) < 1e-12)
        w0_diag = 1.0;

    dim3 threads(64, 4, 1);
    dim3 blocks(static_cast<unsigned int>((Nz + 63) / 64),
                static_cast<unsigned int>((Ny + 3) / 4),
                static_cast<unsigned int>(total_spin_grids * Nx));

    launch_fill_periodic_halo<WaveT, HALO>(d_u, total_spin_grids, Nx, Ny, Nz,
                                           Gx, Gy, Gz, periodic, stream);

    launch_eval_full_residual_wave<WaveT>(d_u, d_vnl, d_vloc_wave, d_eig_wave,
                                          d_r_wave, d_r_32, my_states, Nx, Ny,
                                          Nz, Gx, Gy, Gz, fine_taps, stream,
                                          nspin);

    launch_exact_rayleigh_update<WaveT, HALO>(
        d_u, d_r_32, d_norm_partials, h_eig_wave, h_eig_32, d_eig_wave,
        d_eig_32, eig_mix_fraction, eig_max_step, vel, my_states, Nx, Ny, Nz,
        Gx, Gy, Gz, DOT_BLOCKS, stream, nspin);

    launch_renormalize_wavefunctions<WaveT, HALO>(
        d_u, d_norm_partials, d_inv_norms, vel, my_states, Nx, Ny, Nz, Gx, Gy,
        Gz, DOT_BLOCKS, stream, nspin);

    launch_fill_periodic_halo<WaveT, HALO>(d_u, total_spin_grids, Nx, Ny, Nz,
                                           Gx, Gy, Gz, periodic, stream);

    launch_eval_full_residual_wave<WaveT>(d_u, d_vnl, d_vloc_wave, d_eig_wave,
                                          d_r_wave, d_r_32, my_states, Nx, Ny,
                                          Nz, Gx, Gy, Gz, fine_taps, stream,
                                          nspin);

    GPU_LAUNCH((mgsmoother_init_p_wave_kernel<WaveT, HALO>), blocks, threads, 0, stream, d_p_wave, d_r_wave, d_vloc_wave, w0_diag, Nx, Ny, Nz, Gx, Gy, Gz,
        nspin);

    double a = 0.0;
    double b = 0.0;

    for (int k = 0; k < order; ++k) {
        if (k == 0) {
            a = 2.0 / theta;
            b = 0.0;
        } else if (k == 1) {
            a = 2.0 / theta;
            b = (a * delta * delta) / 4.0;
        } else {
            const double beta_new = 1.0 / (2.0 * sigma - b);
            b = beta_new;
            a = 2.0 * beta_new / delta;
        }

        GPU_LAUNCH((mgsmoother_axpy_u_wave_kernel<WaveT, HALO>), blocks, threads, 0, stream, d_u, d_p_wave, a, Nx, Ny, Nz, Gx, Gy, Gz);

        launch_renormalize_wavefunctions<WaveT, HALO>(
            d_u, d_norm_partials, d_inv_norms, vel, my_states, Nx, Ny, Nz, Gx,
            Gy, Gz, DOT_BLOCKS, stream, nspin);

        launch_fill_periodic_halo<WaveT, HALO>(d_u, total_spin_grids, Nx, Ny,
                                               Nz, Gx, Gy, Gz, periodic,
                                               stream);

        launch_eval_full_residual_wave<WaveT>(
            d_u, d_vnl, d_vloc_wave, d_eig_wave, d_r_wave, d_r_32, my_states,
            Nx, Ny, Nz, Gx, Gy, Gz, fine_taps, stream, nspin);

        launch_exact_rayleigh_update<WaveT, HALO>(
            d_u, d_r_32, d_norm_partials, h_eig_wave, h_eig_32, d_eig_wave,
            d_eig_32, eig_mix_fraction, eig_max_step, vel, my_states, Nx, Ny,
            Nz, Gx, Gy, Gz, DOT_BLOCKS, stream, nspin);

        if (k + 1 < order) {
            launch_eval_full_residual_wave<WaveT>(
                d_u, d_vnl, d_vloc_wave, d_eig_wave, d_r_wave, d_r_32,
                my_states, Nx, Ny, Nz, Gx, Gy, Gz, fine_taps, stream, nspin);

            GPU_LAUNCH((mgsmoother_update_p_wave_kernel<WaveT, HALO>), blocks, threads, 0, stream, d_p_wave, d_r_wave,
                                                 d_vloc_wave, w0_diag, b, Nx,
                                                 Ny, Nz, Gx, Gy, Gz, nspin);
        }
    }
}

