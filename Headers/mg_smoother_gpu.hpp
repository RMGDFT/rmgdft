#pragma once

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
// (`mg_smoother.cpp` / `MgEigState`).
//
// Algorithm Overview:
//   Smooths high-frequency error components on the finest Kohn-Sham grid for
//   the shifted eigenvalue problem (H - eps_b) psi_b = 0 using a three-term
//   Chebyshev recurrence accelerated by local diagonal Jacobi scaling:
//     D(r) = |w0_diag - V_loc(r)|
//   where `w0_diag` is the central kinetic stencil weight (-1/2 nabla^2).
//   At each Chebyshev iteration k = 0 .. order - 1, the smoother advances
//   the search direction `p_wave` and trial wavefunction `u_wave`, renormalizes
//   `u_wave`, recomputes the full canonical residual r = eps_b * u - H * u
//   (including nonlocal pseudopotential V_nl |u>), and updates the per-band
//   Rayleigh quotient eigenvalue `d_eig_wave`.
// ============================================================================

// ============================================================================
// launch_eval_full_residual_wave
// ============================================================================
// Evaluates the full Kohn-Sham residual in canonical precision (`WaveT`):
//     r_wave = eig_wave * u - (T_k + V_loc) u - vnl
// while simultaneously downcasting `r_wave` into `d_r_32` (`LowT`) for
// reduced-precision Rayleigh quotient inner products and multigrid transfer.
// ============================================================================
template <typename WaveT>
inline void launch_eval_full_residual_wave(
    const WaveT *d_u, const WaveT *d_vnl,
    const typename PrecisionTraits<WaveT>::RealT *d_vloc_wave,
    const typename PrecisionTraits<WaveT>::RealT *d_eig_wave, WaveT *d_r_wave,
    typename PrecisionTraits<WaveT>::LowT *d_r_32, int my_states, int Nx,
    int Ny, int Nz, int Gx, int Gy, int Gz,
    const std::vector<StencilTap<std::complex<double>>> &fine_taps,
    gpuStream_t stream = nullptr) {
    launch_fine_residual_and_downcast<WaveT>(
        d_u, d_vnl, d_vloc_wave, d_eig_wave, d_r_32, my_states, Nx, Ny, Nz, Gx,
        Gy, Gz, fine_taps, stream, d_r_wave);
}

// ============================================================================
// mgsmoother_init_p_wave_kernel
// ============================================================================
// Initializes the Chebyshev search direction `p_wave` on step k = 0 via local
// Jacobi diagonal preconditioning:
//     p_wave[b, r] = r_wave[b, r] / max(|w0_diag - V_loc[r]|, 1e-12)
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void mgsmoother_init_p_wave_kernel(
    WaveT *HIP_RESTRICT p_wave, const WaveT *HIP_RESTRICT r_wave,
    const typename PrecisionTraits<WaveT>::RealT *HIP_RESTRICT vloc,
    double w0_diag, int Nx, int Ny, int Nz, int Gx, int Gy, int Gz) {
    using RealT = typename PrecisionTraits<WaveT>::RealT;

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

    size_t grid_idx =
        (static_cast<size_t>(ix + HaloRadius) * static_cast<size_t>(Gy) +
         static_cast<size_t>(iy + HaloRadius)) *
            static_cast<size_t>(Gz) +
        static_cast<size_t>(iz + HaloRadius);
    size_t idx = static_cast<size_t>(b) * state_stride + grid_idx;

    double denom = fabs(w0_diag - static_cast<double>(vloc[grid_idx]));
    RealT dinv = (denom > 1e-12) ? static_cast<RealT>(1.0 / denom) : RealT{1};
    p_wave[idx] = r_wave[idx] * dinv;
}

// ============================================================================
// mgsmoother_update_p_wave_kernel
// ============================================================================
// Updates the three-term Chebyshev search direction `p_wave` between smoothing
// steps using Jacobi-preconditioned residual plus momentum coefficient `b_coeff`:
//     p_wave[b, r] = r_wave[b, r] / max(|w0_diag - V_loc[r]|, 1e-12)
//                    + b_coeff * p_wave[b, r]
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void mgsmoother_update_p_wave_kernel(
    WaveT *HIP_RESTRICT p_wave, const WaveT *HIP_RESTRICT r_wave,
    const typename PrecisionTraits<WaveT>::RealT *HIP_RESTRICT vloc,
    double w0_diag, double b_coeff, int Nx, int Ny, int Nz, int Gx, int Gy,
    int Gz) {
    using RealT = typename PrecisionTraits<WaveT>::RealT;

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

    size_t grid_idx =
        (static_cast<size_t>(ix + HaloRadius) * static_cast<size_t>(Gy) +
         static_cast<size_t>(iy + HaloRadius)) *
            static_cast<size_t>(Gz) +
        static_cast<size_t>(iz + HaloRadius);
    size_t idx = static_cast<size_t>(b) * state_stride + grid_idx;

    double denom = fabs(w0_diag - static_cast<double>(vloc[grid_idx]));
    RealT dinv = (denom > 1e-12) ? static_cast<RealT>(1.0 / denom) : RealT{1};
    RealT bc = static_cast<RealT>(b_coeff);
    p_wave[idx] = r_wave[idx] * dinv + p_wave[idx] * bc;
}

// ============================================================================
// mgsmoother_axpy_u_wave_kernel
// ============================================================================
// Advances the interior trial wavefunction `u_wave` along the Chebyshev search
// direction `p_wave` with step weight `a_coeff`:
//     u_wave[b, r] += a_coeff * p_wave[b, r]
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

    u_wave[idx] += static_cast<RealT>(a_coeff) * p_wave[idx];
}
// ============================================================================
// launch_rmg_mgsmoother_gpu
// ============================================================================
// Host driver for RMGDFT's Jacobi-preconditioned Chebyshev fine-grid smoother
// (`mg_smoother.cpp`), executed batched across `my_states` on `stream`:
//   1. Derives the Chebyshev ellipse center `theta = 0.5 * (lmax + lmin)`,
//      half-width `delta = 0.5 * (lmax - lmin)`, eccentricity `sigma = theta / delta`,
//      and central kinetic diagonal `w0_diag` from `fine_taps`.
//   2. Refreshes periodic halos on `d_u`, evaluates the initial full residual
//      (including `d_vnl`), updates the Rayleigh quotient eigenvalues, and
//      renormalizes `d_u`.
//   3. Re-evaluates the residual and initializes `d_p_wave` via diagonal Jacobi
//      scaling.
//   4. Runs `order` three-term Chebyshev recurrence iterations (`k = 0 .. order - 1`),
//      advancing `d_u += a * d_p_wave`, renormalizing `d_u`, updating halos,
//      recomputing the residual and Rayleigh eigenvalue, and updating `d_p_wave`.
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
    bool print_diag = false) {
    (void)print_diag;
    if (my_states <= 0)
        return;
    constexpr int DOT_BLOCKS = 256;

    // Chebyshev spectral interval parameters on [lmin, lmax].
    const double theta =
        0.5 * (static_cast<double>(lmax) + static_cast<double>(lmin));
    const double delta =
        0.5 * (static_cast<double>(lmax) - static_cast<double>(lmin));
    const double sigma = (std::abs(delta) > 1e-12) ? (theta / delta) : 1.0;

    // Extract the central diagonal weight w0 of the kinetic stencil for local
    // Jacobi preconditioning |w0 - V_loc(r)|.
    //    double w0_diag = fine_taps.empty() ? 1.0 :
    //    fine_taps.at(0).weight.real();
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
                static_cast<unsigned int>(my_states * Nx));

    // Initial residual evaluation, Rayleigh eigenvalue refresh, and normalization
    // before entering the Chebyshev smoothing recurrence.
    launch_fill_periodic_halo<WaveT, HALO>(d_u, my_states, Nx, Ny, Nz, Gx, Gy, Gz,
                                        periodic, stream);

    launch_eval_full_residual_wave<WaveT>(d_u, d_vnl, d_vloc_wave, d_eig_wave,
                                          d_r_wave, d_r_32, my_states, Nx, Ny,
                                          Nz, Gx, Gy, Gz, fine_taps, stream);

    launch_exact_rayleigh_update<WaveT, HALO>(
        d_u, d_r_32, d_norm_partials, h_eig_wave, h_eig_32, d_eig_wave,
        d_eig_32, eig_mix_fraction, eig_max_step, vel, my_states, Nx, Ny, Nz,
        Gx, Gy, Gz, DOT_BLOCKS, stream);

    launch_renormalize_wavefunctions<WaveT, HALO>(
        d_u, d_norm_partials, d_inv_norms, vel, my_states, Nx, Ny, Nz, Gx, Gy,
        Gz, DOT_BLOCKS, stream);

    // Recompute residual with updated Rayleigh eigenvalues and initialize the
    // first Jacobi-scaled Chebyshev search vector d_p_wave.
    launch_fill_periodic_halo<WaveT, HALO>(d_u, my_states, Nx, Ny, Nz, Gx, Gy, Gz,
                                        periodic, stream);

    launch_eval_full_residual_wave<WaveT>(d_u, d_vnl, d_vloc_wave, d_eig_wave,
                                          d_r_wave, d_r_32, my_states, Nx, Ny,
                                          Nz, Gx, Gy, Gz, fine_taps, stream);

    mgsmoother_init_p_wave_kernel<WaveT, HALO><<<blocks, threads, 0, stream>>>(
        d_p_wave, d_r_wave, d_vloc_wave, w0_diag, Nx, Ny, Nz, Gx, Gy, Gz);

    double a = 0.0;
    double b = 0.0;

    // Three-term Chebyshev recurrence loop (default order = 3).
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

        // Advance trial wavefunction u <- u + a * p, renormalize, and refresh
        // periodic halos + residual + Rayleigh quotient.
        mgsmoother_axpy_u_wave_kernel<WaveT, HALO><<<blocks, threads, 0, stream>>>(
            d_u, d_p_wave, a, Nx, Ny, Nz, Gx, Gy, Gz);

        launch_renormalize_wavefunctions<WaveT, HALO>(
            d_u, d_norm_partials, d_inv_norms, vel, my_states, Nx, Ny, Nz, Gx,
            Gy, Gz, DOT_BLOCKS, stream);

        launch_fill_periodic_halo<WaveT, HALO>(d_u, my_states, Nx, Ny, Nz, Gx, Gy,
                                            Gz, periodic, stream);

        launch_eval_full_residual_wave<WaveT>(
            d_u, d_vnl, d_vloc_wave, d_eig_wave, d_r_wave, d_r_32, my_states,
            Nx, Ny, Nz, Gx, Gy, Gz, fine_taps, stream);

        launch_exact_rayleigh_update<WaveT, HALO>(
            d_u, d_r_32, d_norm_partials, h_eig_wave, h_eig_32, d_eig_wave,
            d_eig_32, eig_mix_fraction, eig_max_step, vel, my_states, Nx, Ny,
            Nz, Gx, Gy, Gz, DOT_BLOCKS, stream);

        // On intermediate steps, recompute residual with the newly updated
        // Rayleigh eigenvalue and advance search direction p <- D^{-1} r + b * p.
        if (k + 1 < order) {
            launch_eval_full_residual_wave<WaveT>(
                d_u, d_vnl, d_vloc_wave, d_eig_wave, d_r_wave, d_r_32,
                my_states, Nx, Ny, Nz, Gx, Gy, Gz, fine_taps, stream);

            mgsmoother_update_p_wave_kernel<WaveT, HALO>
                <<<blocks, threads, 0, stream>>>(d_p_wave, d_r_wave,
                                                 d_vloc_wave, w0_diag, b, Nx,
                                                 Ny, Nz, Gx, Gy, Gz);
        }
    }
}

