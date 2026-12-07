#pragma once

#include "chebyshev_rmmdiis.hpp"
#include "custom_stencils.hpp"
#include "multigrid_transfer.hpp"
#include "periodic_halo.hpp"
#include <type_traits>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdint>
#include <vector>

// ============================================================================
// multigrid_preconditioner.hpp
// ============================================================================
// GPU port of RMGDFT's CPU multigrid Helmholtz preconditioner (Mgrid),
// operating in reduced precision (LowT = float or std::complex<float>) for
// batched defect-correction preconditioning inside the RMM-DIIS eigensolver
// (MgEigState / RmmDiis).
//
// Hierarchy & Discretization:
//   - Level 0 (finest Kohn-Sham grid): Uses the high-order fine-grid stencil
//     (orders 4..12 -> ghost halo radius 4, 5, or 6) with the full local
//     potential V_loc(r) and per-band Rayleigh eigenvalue shifts eps_b.
//   - Levels 1 .. num_levels - 1 (2x-coarsened multigrid hierarchy): Uses 2nd-
//     order compact stencils (1-cell ghost halo) with zero potential/eigenvalue
//     and a positive Helmholtz shift (helmholtz_shift * 4^(l-1)) to damp low-
//     frequency residual components across all 13 Bravais lattices.
// ============================================================================

double coarse_lambda_max(int level);
double coarse_lambda_min(int level);

// Per-level grid geometry, spectral bounds, and Chebyshev smoother degrees
// for a single level of the multigrid V-cycle.
struct MultigridLevelConfig {
    int Nx = 0, Ny = 0, Nz = 0;           // Interior grid dimensions
    int Gx = 0, Gy = 0, Gz = 0;           // Ghost-padded grid dimensions
    int halo = 1;                         // Ghost halo width (fine_halo_ on l=0, 1 on l>=1)
    float lambda_min = 0.1f;              // Lower Chebyshev spectral bound
    float lambda_max = 10.0f;             // Upper Chebyshev spectral bound
    int pre_smooth_deg = 2;               // Pre-smoothing Chebyshev polynomial degree
    int post_smooth_deg = 2;              // Post-smoothing Chebyshev polynomial degree
};

// ============================================================================
// MultigridPreconditioner<LowT>
// ============================================================================
// Manages device scratch buffers, per-level Helmholtz stencils, spectral
// bounds, and V-cycle execution for `my_band_states` contiguous wavefunctions.
// ============================================================================
template <typename LowT> class MultigridPreconditioner {
  public:
    using WeightT = typename PrecisionTraits<LowT>::WeightT;

    // Constructs the multigrid level hierarchy, allocates device error/RHS
    // and Chebyshev scratch buffers, and compiles the level stencils.
    MultigridPreconditioner(
        int my_band_states, int Nx0, int Ny0, int Nz0, int num_levels,
        const std::vector<StencilTap<std::complex<double>>> &fine_taps_8th,
        const std::vector<std::vector<StencilTap<std::complex<double>>>>
            &coarse_taps_2nd_per_level,
        double fine_lambda_min, double fine_lambda_max, double helmholtz_shift,
        int pre_smooth_deg = 2, int post_smooth_deg = 2,
        int coarsest_solve_deg = 6)
        : my_band_states_(my_band_states), num_levels_(num_levels),
          coarsest_solve_deg_(coarsest_solve_deg),
          helmholtz_shift_(helmholtz_shift) {
        assert(num_levels_ >= 1);
        assert(static_cast<int>(coarse_taps_2nd_per_level.size()) >=
               num_levels_ - 1);

        // Determine the required Level-0 ghost halo radius from the maximum
        // stencil reach (clamped to >= 4 to match the padded solver buffers).
        fine_halo_ = 4;
        for (const auto &tap : fine_taps_8th) {
            fine_halo_ = std::max({fine_halo_, std::abs(tap.dx), std::abs(tap.dy), std::abs(tap.dz)});
        }

        levels_.resize(static_cast<size_t>(num_levels_));
        d_e_.resize(static_cast<size_t>(num_levels_), nullptr);
        d_rhs_.resize(static_cast<size_t>(num_levels_), nullptr);

        int cur_nx = Nx0, cur_ny = Ny0, cur_nz = Nz0;
        size_t max_state_elems = 0;

        // Configure grid dimensions (2x coarsening per level) and allocate
        // coarse-level error (d_e_) and residual (d_rhs_) device arrays.
        // Level 0 uses caller-supplied d_e0 and d_r0 buffers directly.
        for (int l = 0; l < num_levels_; ++l) {
            size_t ul = static_cast<size_t>(l);
            int h = (l == 0) ? fine_halo_ : 1;

            MultigridLevelConfig cfg{};
            cfg.Nx = cur_nx;
            cfg.Ny = cur_ny;
            cfg.Nz = cur_nz;
            cfg.halo = h;
            cfg.Gx = cur_nx + 2 * h;
            cfg.Gy = cur_ny + 2 * h;
            cfg.Gz = cur_nz + 2 * h;
            cfg.pre_smooth_deg =
                (l == num_levels_ - 1) ? coarsest_solve_deg_ : pre_smooth_deg;
            cfg.post_smooth_deg = (l == num_levels_ - 1) ? 0 : post_smooth_deg;
            levels_.at(ul) = cfg;

            size_t grid_elems = static_cast<size_t>(cfg.Gx) *
                                static_cast<size_t>(cfg.Gy) *
                                static_cast<size_t>(cfg.Gz);
            size_t band_elems = std::max<size_t>(
                1, static_cast<size_t>(my_band_states_) * grid_elems);
            if (l == 0)
                max_state_elems = band_elems;

            if (l > 0) {
                (void)gpuMalloc(&d_e_.at(ul), band_elems * sizeof(LowT));
                (void)gpuMalloc(&d_rhs_.at(ul), band_elems * sizeof(LowT));
                (void)gpuMemset(d_e_.at(ul), 0, band_elems * sizeof(LowT));
                (void)gpuMemset(d_rhs_.at(ul), 0, band_elems * sizeof(LowT));
            }

            cur_nx = (cur_nx + 1) / 2;
            cur_ny = (cur_ny + 1) / 2;
            cur_nz = (cur_nz + 1) / 2;
        }

        levels_.at(0).lambda_min = static_cast<float>(fine_lambda_min);
        levels_.at(0).lambda_max = static_cast<float>(fine_lambda_max);

        // Allocate zeroed potential and eigenvalue arrays used by the coarse
        // Helmholtz operator (-1/2 nabla^2 + level_shift) on levels l >= 1.
        size_t lvl1_grid_elems =
            (num_levels_ > 1) ? static_cast<size_t>(levels_.at(1).Gx) *
                                    static_cast<size_t>(levels_.at(1).Gy) *
                                    static_cast<size_t>(levels_.at(1).Gz)
                              : 1;
        size_t safe_states = static_cast<size_t>(std::max(1, my_band_states_));
        (void)gpuMalloc(&d_zero_vloc_, lvl1_grid_elems * sizeof(float));
        (void)gpuMalloc(&d_zero_eig_, safe_states * sizeof(float));
        (void)gpuMemset(d_zero_vloc_, 0, lvl1_grid_elems * sizeof(float));
        (void)gpuMemset(d_zero_eig_, 0, safe_states * sizeof(float));

        // Allocate shared Chebyshev smoother work vectors sized for Level 0.
        (void)gpuMalloc(&d_cheb_d_, max_state_elems * sizeof(LowT));
        (void)gpuMalloc(&d_cheb_Au_, max_state_elems * sizeof(LowT));
        (void)gpuMalloc(&d_res_scratch_, max_state_elems * sizeof(LowT));
        (void)gpuMemset(d_cheb_d_, 0, max_state_elems * sizeof(LowT));
        (void)gpuMemset(d_cheb_Au_, 0, max_state_elems * sizeof(LowT));
        (void)gpuMemset(d_res_scratch_, 0, max_state_elems * sizeof(LowT));

        coarse_stencils_.resize(
            static_cast<size_t>(std::max(0, num_levels_ - 1)));
        update_stencils(fine_taps_8th, coarse_taps_2nd_per_level);
    }

    // Synchronizes device work and frees all per-level and scratch allocations.
    ~MultigridPreconditioner() {
        (void)gpuDeviceSynchronize();
        for (int l = 1; l < num_levels_; ++l) {
            size_t ul = static_cast<size_t>(l);
            if (d_e_.at(ul) != nullptr)
                (void)gpuFree(d_e_.at(ul));
            if (d_rhs_.at(ul) != nullptr)
                (void)gpuFree(d_rhs_.at(ul));
        }
        if (d_zero_vloc_ != nullptr)
            (void)gpuFree(d_zero_vloc_);
        if (d_zero_eig_ != nullptr)
            (void)gpuFree(d_zero_eig_);
        if (d_cheb_d_ != nullptr)
            (void)gpuFree(d_cheb_d_);
        if (d_cheb_Au_ != nullptr)
            (void)gpuFree(d_cheb_Au_);
        if (d_res_scratch_ != nullptr)
            (void)gpuFree(d_res_scratch_);
    }

    MultigridPreconditioner(const MultigridPreconditioner &) = delete;
    MultigridPreconditioner &
    operator=(const MultigridPreconditioner &) = delete;
    // Compiles the Level-0 high-order stencil and per-level coarse 2nd-order
    // Helmholtz stencils, and computes tight Fourier spectral bounds
    // [lambda_min, lambda_max] for Chebyshev smoothing on each coarse level.
    void update_stencils(
        const std::vector<StencilTap<std::complex<double>>> &fine_taps_8th,
        const std::vector<std::vector<StencilTap<std::complex<double>>>>
            &coarse_taps_2nd_per_level) {
        assert(static_cast<int>(coarse_taps_2nd_per_level.size()) >=
               num_levels_ - 1);

        // Instantiate the Level-0 stencil for the active halo radius (4, 5, or 6).
        if (fine_halo_ == 4)      fine_stencil_ = make_custom_stencil<WeightT, 4, 168>(fine_taps_8th);
        else if (fine_halo_ == 5) fine_stencil_ = make_custom_stencil<WeightT, 5, 168>(fine_taps_8th);
        else                      fine_stencil_ = make_custom_stencil<WeightT, 6, 168>(fine_taps_8th);


        constexpr int N_SAMPLE = 16;
        constexpr double TWO_PI_OVER_N =
            2.0 * 3.14159265358979323846 / static_cast<double>(N_SAMPLE);

        for (int l = 1; l < num_levels_; ++l) {
            size_t ul = static_cast<size_t>(l);
            size_t idx = ul - 1;

            // Add the positive Helmholtz shift (scaled by 4^(l-1) for 2x grid
            // coarsening) to the central tap to ensure positive definiteness.
            double level_shift = helmholtz_shift_ * std::pow(4.0, l - 1);

            std::vector<StencilTap<std::complex<double>>> helm_taps =
                coarse_taps_2nd_per_level.at(idx);
            bool found_center = false;
            double off_diag_abs_sum = 0.0;
            double diag_real = 0.0;
            for (auto &tap : helm_taps) {
                if (tap.dx == 0 && tap.dy == 0 && tap.dz == 0) {
                    tap.weight += std::complex<double>(level_shift, 0.0);
                    diag_real += tap.weight.real();
                    found_center = true;
                } else {
                    off_diag_abs_sum += std::abs(tap.weight);
                }
            }
            if (!found_center) {
                helm_taps.insert(
                    helm_taps.begin(),
                    StencilTap<std::complex<double>>{
                        0, 0, 0, std::complex<double>(level_shift, 0.0)});
                diag_real += level_shift;
            }

            coarse_stencils_.at(idx) =
                make_custom_stencil<WeightT, 1, 26>(helm_taps);

            // Tight spectral upper bound across all 13 Bravais lattices:
            // Fourier symbol maximum over [0, 2*pi)^3, capped by Gershgorin bound.
            double gershgorin_bound = diag_real + off_diag_abs_sum;
            double fourier_max = 0.0;
            for (int ix = 0; ix < N_SAMPLE; ++ix) {
                double tx = ix * TWO_PI_OVER_N;
                for (int iy = 0; iy < N_SAMPLE; ++iy) {
                    double ty = iy * TWO_PI_OVER_N;
                    for (int iz = 0; iz < N_SAMPLE; ++iz) {
                        double tz = iz * TWO_PI_OVER_N;
                        double eig_val = 0.0;
                        for (const auto &tap : helm_taps) {
                            double phase =
                                tx * tap.dx + ty * tap.dy + tz * tap.dz;
                            eig_val += tap.weight.real() * std::cos(phase) -
                                       tap.weight.imag() * std::sin(phase);
                        }
                        if (eig_val > fourier_max) {
                            fourier_max = eig_val;
                        }
                    }
                }
            }

            double gershgorin_upper = diag_real + off_diag_abs_sum;
            double gershgorin_lower = std::max(0.0, diag_real - off_diag_abs_sum);
            double spec_max = std::min(gershgorin_upper, 1.02 * fourier_max);

            // Use unscaled helmholtz_shift_ (constant across all levels l) so every level
            // in the V-cycle uses the exact same safety_margin:
            // - Extreme large cells like (392, 44, 44) (helmholtz_shift_ ~ 2.6e-8 < 1e-6): 1.15 + 0.105
            // - All normal cells (1x & 2x hex and cubic, helmholtz_shift_ ~ 2.7e-5): uniform 1.03 + 0.08
            bool extreme_large_cell = (helmholtz_shift_ < 1e-6);

            double safety_margin = extreme_large_cell ? 1.15 : 1.03;
            double min_ratio     = extreme_large_cell ? 0.105 : 0.08;

            double gershgorin_max = safety_margin * std::max(1e-6, spec_max);
            double gershgorin_min = std::max(min_ratio * gershgorin_max, 0.95 * gershgorin_lower);

            if (l == num_levels_ - 1) {
                // Match RMGDFT CPU's damped Jacobi (omega = 6.0 / 7.0 -> theta = (7.0 / 6.0) * diag_real)
                gershgorin_max = (7.0 / 6.0) * diag_real;
                gershgorin_min = 0.999 * gershgorin_max;
            }

            levels_.at(ul).lambda_min = static_cast<float>(gershgorin_min);
            levels_.at(ul).lambda_max = static_cast<float>(gershgorin_max);
        }
    }

    // Applies `degree` iterations of Chebyshev polynomial smoothing on the
    // finest Kohn-Sham grid (Level 0) for the shifted operator (H - eps_b).
    void smooth_fine_level(LowT *d_e0, const LowT *d_r0, const float *d_vloc_0,
                           const float *d_eigvals_fp32, int degree,
                           bool zero_initial_guess, bool periodic,
                           gpuStream_t stream) {
        if (my_band_states_ <= 0 || degree <= 0)
            return;
        const auto &fine = levels_.at(0);
        auto run_smooth = [&](auto h_tag) {
            constexpr int H = decltype(h_tag)::value;
            chebyshev_smooth_batched<LowT, H, 168>(
                d_e0, d_cheb_d_, d_cheb_Au_, d_r0, d_vloc_0, d_eigvals_fp32,
                my_band_states_, fine.Nx, fine.Ny, fine.Nz, fine.Gx, fine.Gy,
                fine.Gz, fine_stencil_, fine.lambda_min, fine.lambda_max, degree,
                zero_initial_guess, periodic, stream);
        };
        if (fine_halo_ == 4)      run_smooth(std::integral_constant<int, 4>{});
        else if (fine_halo_ == 5) run_smooth(std::integral_constant<int, 5>{});
        else                      run_smooth(std::integral_constant<int, 6>{});
    }
    // Executes a coarse-grid V-cycle correction on levels 1 .. num_levels_ - 1
    // to damp low-frequency components of the fine-grid residual `d_r0`,
    // prolongating the resulting Helmholtz error correction back into `d_e0`.
    void coarse_helmholtz_correction(LowT *d_e0, const LowT *d_r0,
                                     bool periodic, gpuStream_t stream) {
        if (my_band_states_ <= 0 || num_levels_ <= 1)
            return;

        // 1. Restrict fine-grid residual d_r0 -> d_rhs_[1] using full-weighting
        //    trilinear restriction from Level 0 (halo 4/5/6) to Level 1 (halo 1).
        {
            const auto &fine = levels_.at(0);
            const auto &crse = levels_.at(1);
            auto restrict_fine = [&](auto h_tag) {
                constexpr int H = decltype(h_tag)::value;
                launch_fill_periodic_halo<LowT, H>(
                    const_cast<LowT *>(d_r0), my_band_states_, fine.Nx, fine.Ny,
                    fine.Nz, fine.Gx, fine.Gy, fine.Gz, periodic, stream);
                launch_restrict_3d<LowT, H, 1>(
                    d_r0, d_rhs_.at(1), my_band_states_, fine.Nx, fine.Ny, fine.Nz,
                    fine.Gx, fine.Gy, fine.Gz, crse.Nx, crse.Ny, crse.Nz, crse.Gx,
                    crse.Gy, crse.Gz, periodic, stream);
            };
            if (fine_halo_ == 4)      restrict_fine(std::integral_constant<int, 4>{});
            else if (fine_halo_ == 5) restrict_fine(std::integral_constant<int, 5>{});
            else                      restrict_fine(std::integral_constant<int, 6>{});
        }

        // 2. Downward V-cycle sweep across coarse levels 1 .. num_levels_ - 2:
        //    pre-smooth error d_e_[l], compute residual r = rhs - A * e, and
        //    restrict to level l + 1.
        for (int l = 1; l < num_levels_ - 1; ++l) {
            size_t ul = static_cast<size_t>(l);
            size_t un = ul + 1;
            const auto &fine = levels_.at(ul);
            const auto &crse = levels_.at(un);
            const auto &st_c = coarse_stencils_.at(ul - 1);

            chebyshev_smooth_batched<LowT, 1, 26>(
                d_e_.at(ul), d_cheb_d_, d_cheb_Au_, d_rhs_.at(ul), d_zero_vloc_,
                d_zero_eig_, my_band_states_, fine.Nx, fine.Ny, fine.Nz,
                fine.Gx, fine.Gy, fine.Gz, st_c, fine.lambda_min,
                fine.lambda_max, fine.pre_smooth_deg, true, periodic, stream);

            launch_shifted_hamiltonian<LowT, 1, 26>(
                d_e_.at(ul), d_cheb_Au_, d_zero_vloc_, d_zero_eig_,
                my_band_states_, fine.Nx, fine.Ny, fine.Nz,
                fine.Gx, fine.Gy, fine.Gz, st_c, periodic, stream);

            compute_residual_vec<LowT, 1>(d_rhs_.at(ul), d_cheb_Au_,
                                          d_res_scratch_, fine, stream);
            launch_fill_periodic_halo<LowT, 1>(
                d_res_scratch_, my_band_states_, fine.Nx, fine.Ny, fine.Nz,
                fine.Gx, fine.Gy, fine.Gz, periodic, stream);
            launch_restrict_3d<LowT, 1, 1>(
                d_res_scratch_, d_rhs_.at(un), my_band_states_, fine.Nx,
                fine.Ny, fine.Nz, fine.Gx, fine.Gy, fine.Gz, crse.Nx, crse.Ny,
                crse.Nz, crse.Gx, crse.Gy, crse.Gz, periodic, stream);

            // Scale restricted residual by 4.0f since level `un` uses the fixed 2h_0 stencil (key * 2.0)
            dim3 threads_c(64, 4, 1);
            dim3 blocks_c(static_cast<unsigned int>((crse.Nz + 63) / 64),
                          static_cast<unsigned int>((crse.Ny + 3) / 4),
                          static_cast<unsigned int>(my_band_states_ * crse.Nx));
            chebyshev_zero_guess_init_kernel<LowT, 1>
                <<<blocks_c, threads_c, 0, stream>>>(
                    d_rhs_.at(un), d_cheb_d_, d_rhs_.at(un), 4.0f,
                    crse.Nx, crse.Ny, crse.Nz, crse.Gx, crse.Gy, crse.Gz);
        }

        // 3. Coarsest Grid Helmholtz Solve (Level num_levels_ - 1) using
        //    damped-Jacobi-equivalent Chebyshev iterations.
        {
            size_t ulast = static_cast<size_t>(num_levels_ - 1);
            const auto &clvl = levels_.at(ulast);
            const auto &st_last = coarse_stencils_.at(ulast - 1);
            //printf("LAMBDA  %f  %f\n", clvl.lambda_min, clvl.lambda_max);
            // this seems to produce better results than a fixed value
            int deg = std::min(clvl.Gx, std::min(clvl.Gy, clvl.Gz)) / 2;
            deg = std::max(deg, 6);
            chebyshev_smooth_batched<LowT, 1, 26>(
                d_e_.at(ulast), d_cheb_d_, d_cheb_Au_, d_rhs_.at(ulast),
                d_zero_vloc_, d_zero_eig_, my_band_states_, clvl.Nx, clvl.Ny,
                clvl.Nz, clvl.Gx, clvl.Gy, clvl.Gz, st_last, clvl.lambda_min,
                clvl.lambda_max, deg, true, periodic, stream);
        }
        // 4. Upward V-cycle sweep across coarse levels num_levels_ - 2 .. 1:
        //    prolongate coarse error correction d_e_[l+1] -> d_e_[l] and apply
        //    post-smoothing sweeps.
        for (int l = num_levels_ - 2; l >= 1; --l) {
            size_t ul = static_cast<size_t>(l);
            size_t un = ul + 1;
            const auto &fine = levels_.at(ul);
            const auto &crse = levels_.at(un);
            const auto &st_c = coarse_stencils_.at(ul - 1);
            launch_fill_periodic_halo<LowT, 1>(
                d_e_.at(un), my_band_states_, crse.Nx, crse.Ny, crse.Nz,
                crse.Gx, crse.Gy, crse.Gz, periodic, stream);
            launch_prolongate_add_3d<LowT, 1, 1>(
                d_e_.at(un), d_e_.at(ul), my_band_states_, fine.Nx, fine.Ny,
                fine.Nz, fine.Gx, fine.Gy, fine.Gz, crse.Nx, crse.Ny, crse.Nz,
                crse.Gx, crse.Gy, crse.Gz, periodic, stream);
            chebyshev_smooth_batched<LowT, 1, 26>(
                d_e_.at(ul), d_cheb_d_, d_cheb_Au_, d_rhs_.at(ul), d_zero_vloc_,
                d_zero_eig_, my_band_states_, fine.Nx, fine.Ny, fine.Nz,
                fine.Gx, fine.Gy, fine.Gz, st_c, fine.lambda_min,
                fine.lambda_max, fine.post_smooth_deg, false, periodic, stream);
        }

        // 5. Prolongate Level 1 Helmholtz error correction directly into zeroed
        //    Level-0 buffer `d_e0` (halo 4, 5, or 6).
        {
            const auto &fine = levels_.at(0);
            const auto &crse = levels_.at(1);
            launch_fill_periodic_halo<LowT, 1>(
                d_e_.at(1), my_band_states_, crse.Nx, crse.Ny, crse.Nz, crse.Gx,
                crse.Gy, crse.Gz, periodic, stream);
            size_t elems0 = static_cast<size_t>(my_band_states_) *
                            static_cast<size_t>(fine.Gx) *
                            static_cast<size_t>(fine.Gy) *
                            static_cast<size_t>(fine.Gz);
            (void)gpuMemsetAsync(d_e0, 0, elems0 * sizeof(LowT), stream);
            auto prolong_fine = [&](auto h_tag) {
                constexpr int H = decltype(h_tag)::value;
                launch_prolongate_add_3d<LowT, H, 1>(
                    d_e_.at(1), d_e0, my_band_states_, fine.Nx, fine.Ny, fine.Nz,
                    fine.Gx, fine.Gy, fine.Gz, crse.Nx, crse.Ny, crse.Nz, crse.Gx,
                    crse.Gy, crse.Gz, periodic, stream);
            };
            if (fine_halo_ == 4)      prolong_fine(std::integral_constant<int, 4>{});
            else if (fine_halo_ == 5) prolong_fine(std::integral_constant<int, 5>{});
            else                      prolong_fine(std::integral_constant<int, 6>{});
        }
    }

    // Accessors for Level-0 solver configuration and spectral bounds.
    int num_levels() const { return num_levels_; }
    int pre_smooth_deg() const { return levels_.at(0).pre_smooth_deg; }
    int post_smooth_deg() const { return levels_.at(0).post_smooth_deg; }
    float fine_lambda_min() const { return levels_.at(0).lambda_min; }
    float fine_lambda_max() const { return levels_.at(0).lambda_max; }

  private:
    // Computes d_res_out = d_rhs - d_Au on the interior of `lvl` by zeroing
    // d_res_out and applying a unit-step Chebyshev residual update.
    template <typename T, int HaloRadius>
    void compute_residual_vec(const T *d_rhs, const T *d_Au, T *d_res_out,
                              const MultigridLevelConfig &lvl,
                              gpuStream_t stream) {
        dim3 threads(64, 4, 1);
        dim3 blocks(static_cast<unsigned int>((lvl.Nz + 63) / 64),
                    static_cast<unsigned int>((lvl.Ny + 3) / 4),
                    static_cast<unsigned int>(my_band_states_ * lvl.Nx));
        chebyshev_zero_guess_init_kernel<T, HaloRadius>
            <<<blocks, threads, 0, stream>>>(d_res_out, d_cheb_d_, d_rhs, 0.0f,
                                             lvl.Nx, lvl.Ny, lvl.Nz, lvl.Gx,
                                             lvl.Gy, lvl.Gz);
        chebyshev_recurrence_update_kernel<T, HaloRadius>
            <<<blocks, threads, 0, stream>>>(d_res_out, d_cheb_d_, d_rhs, d_Au,
                                             1.0f, 0.0f, lvl.Nx, lvl.Ny, lvl.Nz,
                                             lvl.Gx, lvl.Gy, lvl.Gz);
    }

    int fine_halo_ = 4;                                    // Level-0 ghost halo radius (4, 5, or 6)
    int my_band_states_ = 0;                               // Number of states owned by this rank
    int num_levels_ = 1;                                   // Total levels in the V-cycle (>= 1)
    int coarsest_solve_deg_ = 6;                           // Smoother iterations on coarsest level
    double helmholtz_shift_ = 0.01;                        // Positive Helmholtz shift on coarse grids
    FineStencil8th<WeightT> fine_stencil_{};               // Level-0 high-order stencil (up to 168 taps)
    std::vector<CoarseStencil2nd<WeightT>> coarse_stencils_; // Levels 1..L-1 2nd-order stencils
    std::vector<MultigridLevelConfig> levels_;             // Per-level grid geometry & spectral bounds
    std::vector<LowT *> d_e_;                              // Per-level coarse error vectors (l >= 1)
    std::vector<LowT *> d_rhs_;                            // Per-level coarse residual RHS vectors (l >= 1)
    float *d_zero_vloc_ = nullptr;                         // Zero potential buffer for coarse levels
    float *d_zero_eig_ = nullptr;                          // Zero eigenvalue buffer for coarse levels
    LowT *d_cheb_d_ = nullptr;                             // Chebyshev search-direction scratch buffer
    LowT *d_cheb_Au_ = nullptr;                            // Chebyshev matvec output scratch buffer
    LowT *d_res_scratch_ = nullptr;                        // Coarse-level residual scratch buffer
};

