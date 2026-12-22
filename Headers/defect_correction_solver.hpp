#pragma once

#include <cstdlib>
#include "xplatform.h"
#include "chebyshev_rmmdiis.hpp"
#include "custom_stencils.hpp"
#include "mg_smoother_gpu.hpp"
#include "multigrid_preconditioner.hpp"
#include "periodic_halo.hpp"
#include "rayleigh_diis_helpers.hpp"
#include "RmgTimer.h"
#include "const.h"
#include "typedefs.h"
#include "State.h"
#include "rmg_control.h"
#include "Functional.h"

#include <algorithm>
#include <array>
#include <complex>
#include <vector>

// ============================================================================
// defect_correction_solver.hpp
// ============================================================================
// GPU port of RMGDFT's single-step RMM-DIIS + multigrid defect-correction
// eigensolver iteration (`MgEigState::mg_eig_state` / `RmmDiis`), supporting
// both collinear (`nspin = 1`) and noncollinear spinor (`nspin = 2`) states.
// ============================================================================

// ============================================================================
// downcast_field_to_fp32_kernel
// ============================================================================
// Converts interior voxels of a canonical-precision (`WaveT`) state batch
// (launched over `my_states * nspin * Nx` in `blockIdx.z`) into reduced
// precision (`LowT`).
// ============================================================================
template <typename WaveT, int HALO>
HIP_GLOBAL void downcast_field_to_fp32_kernel(
    const WaveT *HIP_RESTRICT src,
    typename PrecisionTraits<WaveT>::LowT *HIP_RESTRICT dst, int Nx, int Ny,
    int Nz, int Gx, int Gy, int Gz) {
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

    size_t idx = static_cast<size_t>(sb) * state_stride +
                 (static_cast<size_t>(ix + HALO) * static_cast<size_t>(Gy) +
                  static_cast<size_t>(iy + HALO)) *
                     static_cast<size_t>(Gz) +
                 static_cast<size_t>(iz + HALO);

    dst[idx] = PrecisionTraits<WaveT>::to_low(src[idx]);
}

// ============================================================================
// project_correction_orthogonal_kernel
// ============================================================================
// Projects out the component of the reduced-precision multigrid error
// correction `corr_32` parallel to the current orbital/spinor `psi`:
//     corr_32[b, spin] <- corr_32[b, spin] - (<Psi_b | Corr_b> * vel) * psi[b, spin]
// Expects `blockIdx.z` launched over `my_states * nspin * Nx`.
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void project_correction_orthogonal_kernel(
    const WaveT *HIP_RESTRICT psi,
    typename PrecisionTraits<WaveT>::LowT *HIP_RESTRICT corr_32,
    const std::complex<double> *HIP_RESTRICT overlaps, double vel, int Nx,
    int Ny, int Nz, int Gx, int Gy, int Gz, int nspin = 1) {
    using LowT = typename PrecisionTraits<WaveT>::LowT;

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

    double scale_vol = (vel > 0.0) ? vel : 1.0;
    Complex<double> ov_raw = rayleigh_to_complex64(overlaps[b]);
    Complex<double> ov(ov_raw.real() * scale_vol, ov_raw.imag() * scale_vol);
    Complex<double> pv = rayleigh_to_complex64(psi[idx]);
    Complex<double> cv = rayleigh_to_complex64(corr_32[idx]);

    corr_32[idx] = rayleigh_cast_from_complex64<LowT>(cv - ov * pv);
}

// ============================================================================
// build_rmmres_signed_kernel
// ============================================================================
// Assembles the preconditioned RMM-DIIS residual vector across `my_states *
// nspin` components:
//     rmmres = (saved_psi - smoothed_psi) - mg_weight * mg_corr_32
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void build_rmmres_signed_kernel(
    const WaveT *HIP_RESTRICT saved_psi, const WaveT *HIP_RESTRICT smoothed_psi,
    const typename PrecisionTraits<WaveT>::LowT *HIP_RESTRICT mg_corr_32,
    bool has_mg_corr, double mg_weight, WaveT *HIP_RESTRICT rmmres_wave,
    typename PrecisionTraits<WaveT>::LowT *HIP_RESTRICT rmmres_32, int Nx,
    int Ny, int Nz, int Gx, int Gy, int Gz) {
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

    WaveT diff = saved_psi[idx] - smoothed_psi[idx];
    if (has_mg_corr && mg_corr_32 != nullptr) {
        diff -= static_cast<RealT>(mg_weight) *
                cast_from_low<WaveT>(mg_corr_32[idx]);
    }
    rmmres_wave[idx] = diff;
    rmmres_32[idx] = PrecisionTraits<WaveT>::to_low(diff);
}

// ============================================================================
// rmm_step_axpy_per_band_kernel
// ============================================================================
// Applies the RMM-DIIS trial extrapolation step across `my_states * nspin`:
//     psi_out[b, spin] = base_psi[b, spin] + lambdas[b] * rmmres_wave[b, spin]
// Expects `blockIdx.z` launched over `my_states * nspin * Nx`.
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void rmm_step_axpy_per_band_kernel(
    const WaveT *HIP_RESTRICT base_psi, const WaveT *HIP_RESTRICT rmmres_wave,
    WaveT *HIP_RESTRICT psi_out,
    const typename PrecisionTraits<WaveT>::RealT *HIP_RESTRICT lambdas, int Nx,
    int Ny, int Nz, int Gx, int Gy, int Gz, int nspin = 1) {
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

    psi_out[idx] = base_psi[idx] + lambdas[b] * rmmres_wave[idx];
}
// ============================================================================
// run_single_defect_correction_gpu
// ============================================================================
// Executes one complete GPU defect-correction + RMM-DIIS + multigrid
// preconditioning iteration for a batch of `my_states` wavefunctions (each
// having `nspin` components: 1 for collinear, 2 for noncollinear spinors):
//
//   Step 1: Snapshot the input orbital/spinor `d_psi_band` into the active
//           RMM-DIIS history slot (`d_saved_psi`).
//   Step 2: Apply fine-grid Chebyshev smoothing (`launch_rmg_mgsmoother_gpu`)
//           and update per-band Rayleigh eigenvalues `d_eig_wave`.
//   Step 3: If `mg.num_levels() > 1`, evaluate the fine-grid residual in
//           canonical precision, solve the coarse-grid Helmholtz V-cycle in
//           reduced precision (`LowT`), and orthogonalize the resulting
//           correction `d_e_32` against `d_psi_band` across all `nspin`
//           components.
//   Step 4: Build the total preconditioned residual
//             rmmres = (saved_psi - smoothed_psi) - mg_weight * mg_corr
//           in canonical (`d_p_wave`) and reduced (`d_hist_r[slot]`) precision.
//   Step 5: When `diis_hist_len >= 2`, assemble the per-band residual Gram
//           matrix, solve the small DIIS linear system for optimal weights
//           `c_m`, perform line minimization along `rmmres` to determine
//           per-band step sizes `lambdas[b]`, and extrapolate:
//             psi_out = sum_m c_m * saved_psi_m + lambdas[b] * rmmres
//   Step 6: Renormalize all updated wavefunctions to unit volume norm.
// ============================================================================
template <typename WaveT, int HALO=4>
void run_single_defect_correction_gpu(
    WaveT *d_psi_band, const WaveT *d_vnl_band,
    const typename PrecisionTraits<WaveT>::RealT *d_vloc_wave,
    typename PrecisionTraits<WaveT>::RealT *d_eig_wave, float *d_eig_32,
    std::vector<typename PrecisionTraits<WaveT>::RealT> &h_eig_wave,
    std::vector<float> &h_eig_32, WaveT *d_r_wave, WaveT *d_p_wave,
    typename PrecisionTraits<WaveT>::LowT *d_r_32,
    typename PrecisionTraits<WaveT>::LowT *d_e_32,
    std::array<WaveT *, 3> &d_hist_psi,
    std::array<typename PrecisionTraits<WaveT>::LowT *, 3> &d_hist_r,
    WaveT *const *d_hist_psi_ptrs,
    typename PrecisionTraits<WaveT>::LowT *const *d_hist_r_ptrs,
    typename PrecisionTraits<WaveT>::LowT *d_diis_coeffs,
    std::complex<double> *d_dot_partials, double *d_norm_partials,
    typename PrecisionTraits<WaveT>::RealT *d_inv_norms,
    MultigridPreconditioner<typename PrecisionTraits<WaveT>::LowT> &mg,
    const std::vector<StencilTap<std::complex<double>>> &fine_taps,
    int diis_hist_len, int my_states, int Nx, int Ny, int Nz, int Gx, int Gy,
    int Gz, double vel = 1.0, bool periodic = true,
    double eig_mix_fraction = 0.7, double eig_max_step = 1.0e6,
    double fg_step = 1.0, gpuStream_t stream = nullptr, int nspin = 1) {
    if (my_states <= 0)
        return;
    using LowT = typename PrecisionTraits<WaveT>::LowT;
    using RealT = typename PrecisionTraits<WaveT>::RealT;
    constexpr int DOT_BLOCKS = 256;
    const int total_spin_grids = my_states * nspin;

    dim3 threads(64, 4, 1);
    dim3 blocks(static_cast<unsigned int>((Nz + 63) / 64),
                static_cast<unsigned int>((Ny + 3) / 4),
                static_cast<unsigned int>(total_spin_grids * Nx));

    int slot = diis_hist_len - 1;
    WaveT *d_saved_psi = d_hist_psi.at(static_cast<size_t>(slot));

    // 1. Save input wavefunction saved_psi into RMM-DIIS history slot
    copy_interior_field_kernel<WaveT, HALO><<<blocks, threads, 0, stream>>>(
        d_psi_band, d_saved_psi, Nx, Ny, Nz, Gx, Gy, Gz);

    // 2. Fine-grid Chebyshev smoother (RMGDFT mg_smoother.cpp, order = 3)
    int smooth_order = (mg.pre_smooth_deg() > 0) ? mg.pre_smooth_deg() : 3;
    double lambda_scale = 1.0;
    // Stability adjustments when exact exchange is switched on
    if(ct.xc_is_hybrid && Functional::is_exx_active())
    {
        smooth_order *= 2;
        lambda_scale = 1.1;
    }
    launch_rmg_mgsmoother_gpu<WaveT, HALO>(
        d_psi_band, d_vnl_band, d_vloc_wave, d_eig_wave, d_eig_32, h_eig_wave,
        h_eig_32, d_r_wave, d_p_wave, d_r_32, d_norm_partials, d_inv_norms,
        fine_taps, lambda_scale*mg.fine_lambda_min(), lambda_scale*mg.fine_lambda_max(), smooth_order,
        my_states, Nx, Ny, Nz, Gx, Gy, Gz, vel, periodic, eig_mix_fraction,
        eig_max_step, stream, false, nspin);

    // 3. Coarse-grid multigrid residual correction (active when mg_num_levels > 1)
    bool has_mg = (mg.num_levels() > 1);
    double mg_weight = 0.25;
    if (has_mg) {
        launch_fill_periodic_halo<WaveT, HALO>(d_psi_band, total_spin_grids, Nx,
                                               Ny, Nz, Gx, Gy, Gz, periodic,
                                               stream);
        launch_eval_full_residual_wave<WaveT>(
            d_psi_band, d_vnl_band, d_vloc_wave, d_eig_wave, d_r_wave, d_r_32,
            my_states, Nx, Ny, Nz, Gx, Gy, Gz, fine_taps, stream, nspin);

        mg.coarse_helmholtz_correction(d_e_32, d_r_32, periodic, stream);

        downcast_field_to_fp32_kernel<WaveT, HALO><<<blocks, threads, 0, stream>>>(
            d_psi_band, d_r_32, Nx, Ny, Nz, Gx, Gy, Gz);
#if 1
        auto ov_gram = compute_batched_gram_m3<LowT, HALO>(
            d_r_32, d_e_32, d_e_32,
            reinterpret_cast<Complex<double>*>(d_dot_partials),
            my_states, Nx, Ny, Nz, Gx, Gy, Gz, DOT_BLOCKS, stream, nspin);
#else
        auto ov_gram = compute_batched_gram_m3<LowT, HALO>(
            d_r_32, d_e_32, d_e_32, d_dot_partials, my_states, Nx, Ny, Nz, Gx,
            Gy, Gz, DOT_BLOCKS, stream, nspin);
#endif
        std::vector<std::complex<double>> h_overlaps(
            static_cast<size_t>(my_states));
        for (int b = 0; b < my_states; ++b) {
            h_overlaps.at(static_cast<size_t>(b)) =
                ov_gram.at(static_cast<size_t>(b)).at(1);
        }
        (void)gpuMemcpyAsync(d_dot_partials, h_overlaps.data(),
                             static_cast<size_t>(my_states) *
                                 sizeof(std::complex<double>),
                             gpuMemcpyHostToDevice, stream);
        // The source is a local host vector: wait for the copy before it goes out of scope.
        (void)gpuStreamSynchronize(stream);

        project_correction_orthogonal_kernel<WaveT, HALO>
            <<<blocks, threads, 0, stream>>>(d_psi_band, d_e_32, d_dot_partials,
                                             vel, Nx, Ny, Nz, Gx, Gy, Gz, nspin);
    }

    // 4. Construct total preconditioned residual rmmres = (saved_psi -
    // smoothed_psi) - mg_weight * mg_corr
    LowT *d_rmmres_slot_32 = d_hist_r.at(static_cast<size_t>(slot));
    build_rmmres_signed_kernel<WaveT, HALO><<<blocks, threads, 0, stream>>>(
        d_saved_psi, d_psi_band, d_e_32, has_mg, mg_weight, d_p_wave,
        d_rmmres_slot_32, Nx, Ny, Nz, Gx, Gy, Gz);
    // 5. RMM-DIIS combination + line-minimized lambda step (matches RmmDiis.cpp
    // compute_lambda)
    if (diis_hist_len >= 2) {
        auto grams = compute_diis_gram_matrix<LowT, HALO>(
            d_hist_r, diis_hist_len,
            reinterpret_cast<Complex<double>*>(d_dot_partials), my_states, Nx,
            Ny, Nz, Gx, Gy, Gz, DOT_BLOCKS, stream, nspin);
        std::vector<LowT> h_coeffs(
            static_cast<size_t>(my_states * diis_hist_len));
#if 0
        std::vector<Complex<double>> c_vec;
        for (int b = 0; b < my_states; ++b) {
            solve_small_diis_system(diis_hist_len,
                                    grams.at(static_cast<size_t>(b)), c_vec);
#else
        std::vector<Complex<double>> c_vec;
        for (int b = 0; b < my_states; ++b) {
            const auto &g_row = grams.at(static_cast<size_t>(b));
            std::vector<Complex<double>> G_mat(g_row.begin(), g_row.end());
            solve_small_diis_system(diis_hist_len, G_mat, c_vec);
#endif
            for (int m = 0; m < diis_hist_len; ++m) {
                h_coeffs.at(static_cast<size_t>(b * diis_hist_len + m)) =
                    cast_scalar_from_complex64<LowT>(
                        c_vec.at(static_cast<size_t>(m)));
            }
        }
        (void)gpuMemcpyAsync(d_diis_coeffs, h_coeffs.data(),
                             static_cast<size_t>(my_states * diis_hist_len) *
                                 sizeof(LowT),
                             gpuMemcpyHostToDevice, stream);
        // The source is a local host vector: wait for the copy before it goes out of scope.
        (void)gpuStreamSynchronize(stream);

        // Line minimization for lambda on vcycle >= 2 (diis_hist_len >= 3,
        // matches MgEigState.cpp line 82)
        std::vector<RealT> h_lambdas(static_cast<size_t>(my_states),
                                     static_cast<RealT>(-0.5 * fg_step));
        if (diis_hist_len >= 2) {
            // d_r_32 = r_init = eig * u0 - H * u0 (using d_saved_psi,
            // d_vnl_band, and d_r_wave scratch)
            launch_fill_periodic_halo<WaveT, HALO>(d_saved_psi,
                                                   total_spin_grids, Nx, Ny, Nz,
                                                   Gx, Gy, Gz, periodic,
                                                   stream);
            launch_eval_full_residual_wave<WaveT>(
                d_saved_psi, d_vnl_band, d_vloc_wave, d_eig_wave, d_r_wave,
                d_r_32, my_states, Nx, Ny, Nz, Gx, Gy, Gz, fine_taps, stream,
                nspin);
            // Zero d_r_wave to act as zero V_nl for H_loc * rmmres, then
            // evaluate r_pr0 into d_e_32
#if 0
            size_t band_bytes = static_cast<size_t>(total_spin_grids) *
                                static_cast<size_t>(Gx) *
                                static_cast<size_t>(Gy) *
                                static_cast<size_t>(Gz) * sizeof(WaveT);
            (void)gpuMemsetAsync(d_r_wave, 0, band_bytes, stream);
            launch_fill_periodic_halo<WaveT, HALO>(d_p_wave, total_spin_grids,
                                                   Nx, Ny, Nz, Gx, Gy, Gz,
                                                   periodic, stream);
            launch_eval_full_residual_wave<WaveT>(
                d_p_wave, d_r_wave, d_vloc_wave, d_eig_wave, d_r_wave, d_e_32,
                my_states, Nx, Ny, Nz, Gx, Gy, Gz, fine_taps, stream, nspin);
#else
            // r_pr0 = eig*p - H_loc*p for the preconditioned residual p (d_p_wave). The nonlocal
            // term is left out, as in the collinear case: the only nonlocal vector available here,
            // d_vnl_band, is V_nl applied to psi, not to p. Using it for noncollinear spinors put
            // V_nl*psi into r_pr0 and gave every band an inconsistent line-search step (clamped to
            // [0.25, 2.5]*fg_step), which slows convergence when the nonlocal term is large.
            // RMG_GPU_MG_NONCOLL_RPR0_VNL=1 restores the old noncollinear behavior for comparison.
            static const bool rpr0_vnl_old = [](){ const char *e = std::getenv("RMG_GPU_MG_NONCOLL_RPR0_VNL");
                                                   return e && std::atoi(e) != 0; }();
            const WaveT *d_vnl_for_rpr0 = d_r_wave;
            if (nspin == 2 && rpr0_vnl_old) {
                d_vnl_for_rpr0 = d_vnl_band;
            } else {
                size_t band_bytes = static_cast<size_t>(total_spin_grids) *
                                    static_cast<size_t>(Gx) *
                                    static_cast<size_t>(Gy) *
                                    static_cast<size_t>(Gz) * sizeof(WaveT);
                (void)gpuMemsetAsync(d_r_wave, 0, band_bytes, stream);
            }
            launch_fill_periodic_halo<WaveT, HALO>(d_p_wave, total_spin_grids,
                                                   Nx, Ny, Nz, Gx, Gy, Gz,
                                                   periodic, stream);
            launch_eval_full_residual_wave<WaveT>(
                d_p_wave, d_vnl_for_rpr0, d_vloc_wave, d_eig_wave, d_r_wave,
                d_e_32, my_states, Nx, Ny, Nz, Gx, Gy, Gz, fine_taps, stream,
                nspin);
#endif
            auto lam_gram = compute_batched_gram_m3<LowT, HALO>(
                d_e_32, d_r_32, d_e_32,
                reinterpret_cast<Complex<double>*>(d_dot_partials), my_states,
                Nx, Ny, Nz, Gx, Gy, Gz, DOT_BLOCKS, stream, nspin);
            for (int b = 0; b < my_states; ++b) {
                const auto &G = lam_gram.at(static_cast<size_t>(b));
                double denom = G.at(0).real(); // <r_pr0 | r_pr0>
                double numer = G.at(1).real(); // Re<r_pr0 | r_init>
                if (denom > 1e-24) {
                    // The optimal step is often well outside [0.25, 2.5]*fg_step (up to
                    // ~3.3*fg_step on AlN), and clamping it to that range held the sweep
                    // back between ~1e-6 and 1e-8 Ha. Keep only a small positive lower bound
                    // (a bad Gram value must not reverse the step) and a generous upper bound.
                    double step_mag = std::clamp(numer / denom, 1.0e-3 * fg_step,
                                                 10.0 * fg_step);
                    h_lambdas.at(static_cast<size_t>(b)) =
                        static_cast<RealT>(-step_mag);
                }
            }
        }
        // Compute optimal DIIS linear combination d_r_wave = sum_m c_m *
        // saved_psi_m
        combine_diis_history_kernel<WaveT, HALO><<<blocks, threads, 0, stream>>>(
            d_hist_psi_ptrs, d_diis_coeffs, d_r_wave, diis_hist_len, Nx, Ny, Nz,
            Gx, Gy, Gz, nspin);
        // Reuse d_inv_norms (already allocated to safe_states * sizeof(RealT))
        // to hold per-band lambdas
        (void)gpuMemcpyAsync(d_inv_norms, h_lambdas.data(),
                             static_cast<size_t>(my_states) * sizeof(RealT),
                             gpuMemcpyHostToDevice, stream);
        // The source is a local host vector: wait for the copy before it goes out of scope.
        (void)gpuStreamSynchronize(stream);
        // This is the extrapolation
        rmm_step_axpy_per_band_kernel<WaveT, HALO><<<blocks, threads, 0, stream>>>(
            d_r_wave, d_p_wave, d_psi_band, d_inv_norms, Nx, Ny, Nz, Gx, Gy,
            Gz, nspin);
    } else if (has_mg) {
        launch_apply_fp32_correction<WaveT, HALO>(
            d_psi_band, d_e_32, total_spin_grids, Nx, Ny, Nz, Gx, Gy, Gz,
            stream, static_cast<float>(mg_weight * fg_step));
    }

    // 6. Renormalize updated wavefunctions so sum_{spin} <psi_{b,spin} |
    // psi_{b,spin}> * vel = 1.
    launch_renormalize_wavefunctions<WaveT, HALO>(
        d_psi_band, d_norm_partials, d_inv_norms, vel, my_states, Nx, Ny, Nz,
        Gx, Gy, Gz, DOT_BLOCKS, stream, nspin);
}

