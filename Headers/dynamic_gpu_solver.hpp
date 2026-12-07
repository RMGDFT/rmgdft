#pragma once

#include "cartesian_transposer.hpp"
#include "chebyshev_rmmdiis.hpp"
#include "custom_stencils.hpp"
#include "defect_correction_solver.hpp"
#include "multigrid_preconditioner.hpp"
#include "rayleigh_diis_helpers.hpp"
#include "ProlongGpuBatch.h"
#include "RmgTimer.h"
#include "const.h"
#include "typedefs.h"
#include "State.h"
#include "rmg_control.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <map>
#include <memory>
#include <mpi.h>
#include <vector>
#include <type_traits> 

// ============================================================================
// dynamic_gpu_solver.hpp
// ============================================================================
// Top-level GPU orchestrator for RMGDFT's RMM-DIIS multigrid eigensolver port
// (MgEigState / RmmDiis / MgridSubspace).
//
// Architecture & Parallel Decomposition:
//   - Bridges RMGDFT's 3D domain-decomposed host wavefunctions (State<T>) with
//     state-decomposed full-grid GPU buffers via CartesianWavefunctionTransposer.
//   - Supports dynamic mixed-precision SCF execution: early SCF steps solve in
//     FP32 (`Wave32T`) for maximum memory-bandwidth throughput, switching to
//     FP64 (`Wave64T`) once residual accuracy tightens, while keeping the
//     multigrid Helmholtz preconditioner in reduced precision (`LowT`).
//   - Maintains per-band-block RMM-DIIS history buffers (`BlockDiisState`) on
//     device across SCF steps for multi-block (`max_block_states < nstates`)
//     calculations.
//   - Reuses the state-decomposed device wavefunction buffers to drive batched
//     GPU charge-density prolongation and accumulation (`ProlongGpuBatch`).
// ============================================================================

// Maps canonical host wavefunction precision (`double` for Gamma-only or
// `std::complex<double>` for general k-points) to FP32, FP64, and multigrid
// reduced-precision device types.
template <typename Canonical64T> struct DualPrecisionTypes;

template <> struct DualPrecisionTypes<double> {
    using Wave32T = float;
    using Wave64T = double;
    using Real64T = double;
    using LowT = float;
    using LowWtT = float;
};

template <> struct DualPrecisionTypes<std::complex<double>> {
    using Wave32T = std::complex<float>;
    using Wave64T = std::complex<double>;
    using Real64T = double;
    using LowT = std::complex<float>;
    using LowWtT = std::complex<float>;
};

// ============================================================================
// DynamicPrecisionGpuSolver<Canonical64T>
// ============================================================================
// Owns device working memory, FP32/FP64 MPI domain-to-state transposers, the
// reduced-precision MultigridPreconditioner, and per-block RMM-DIIS histories.
// ============================================================================
template <typename Canonical64T> class DynamicPrecisionGpuSolver {
  public:
    using Types = DualPrecisionTypes<Canonical64T>;
    using Wave32T = typename Types::Wave32T;
    using Wave64T = typename Types::Wave64T;
    using Real64T = typename Types::Real64T;
    using LowT = typename Types::LowT;
    using LowWtT = typename Types::LowWtT;

    static constexpr int DOT_BLOCKS = 256; // Thread blocks per state for parallel reductions
    static constexpr int MAX_DIIS = 3;     // Maximum RMM-DIIS history depth (matches RMGDFT)

    // Per-block RMM-DIIS history ring buffer stored in device memory, keyed
    // by `block_state_offset` so multi-block SCF sweeps retain independent
    // trial wavefunction (`raw_hist_psi`) and preconditioned residual (`d_hist_r`)
    // histories across iterations.
    struct BlockDiisState {
        int hist_len = 0;
        std::array<void *, MAX_DIIS> raw_hist_psi = {
            {nullptr, nullptr, nullptr}};
        std::array<LowT *, MAX_DIIS> d_hist_r = {{nullptr, nullptr, nullptr}};
        void **raw_hist_psi_ptrs = nullptr; // Device array of pointers into raw_hist_psi
        LowT **d_hist_r_ptrs = nullptr;     // Device array of pointers into d_hist_r
    };

    // Initializes MPI communicators, FP32/FP64 domain-to-state transposers,
    // the multigrid preconditioner, and shared device scratch buffers.
    DynamicPrecisionGpuSolver(
        MPI_Comm parent_comm, int max_block_states, int Nx, int Ny, int Nz,
        SubBox3D my_box, int mg_num_levels,
        const std::vector<StencilTap<std::complex<double>>> &fine_taps_8th,
        const std::vector<std::vector<StencilTap<std::complex<double>>>>
            &coarse_taps_2nd,
        double fine_lambda_min, double fine_lambda_max, double helmholtz_shift,
        double vel = 1.0, bool periodic = true, int desired_mpi_batch = 1024,
        int pre_smooth_deg = 2, int post_smooth_deg = 2,
        int coarsest_solve_deg = 6)
        : max_block_states_(max_block_states), Nx_(Nx), Ny_(Ny), Nz_(Nz),
          vel_(vel), periodic_(periodic), fine_taps_(fine_taps_8th) {
        MPI_Comm_dup(parent_comm, &comm_);
        MPI_Comm_size(comm_, &n_ranks_);
        MPI_Comm_rank(comm_, &rank_);

        // Ghost halo radius scales with Kohn-Sham FD order (4 for order <= 8,
        // 5 for order 10, 6 for order 12).
        fd_halo_ = std::max(4, ct.kohn_sham_fd_order / 2);
        Halo3D halo{fd_halo_, fd_halo_, fd_halo_};
#if GPU_AWARE_MPI
        bool use_gpu_aware_mpi = true;
#else
        bool use_gpu_aware_mpi = false;
#endif
        transposer_32_ =
            std::make_unique<CartesianWavefunctionTransposer<Wave32T>>(
                comm_, max_block_states_, Nx_, Ny_, Nz_, my_box, halo,
                desired_mpi_batch, true, use_gpu_aware_mpi);
        transposer_64_ =
            std::make_unique<CartesianWavefunctionTransposer<Wave64T>>(
                comm_, max_block_states_, Nx_, Ny_, Nz_, my_box, halo,
                desired_mpi_batch, true, use_gpu_aware_mpi);

        my_max_states_ = transposer_64_->my_band_states();
        Gx_ = transposer_64_->Gx();
        Gy_ = transposer_64_->Gy();
        Gz_ = transposer_64_->Gz();

        mg_ = std::make_unique<MultigridPreconditioner<LowT>>(
            my_max_states_, Nx_, Ny_, Nz_, mg_num_levels, fine_taps_8th,
            coarse_taps_2nd, fine_lambda_min, fine_lambda_max, helmholtz_shift,
            pre_smooth_deg, post_smooth_deg, coarsest_solve_deg);

        // Allocate shared device buffers sized for the wider FP64 type so both
        // FP32 and FP64 solver invocations reuse the same allocations.
        size_t safe_states = static_cast<size_t>(std::max(1, my_max_states_));
        size_t grid_elems = static_cast<size_t>(Gx_) *
                            static_cast<size_t>(Gy_) * static_cast<size_t>(Gz_);
        size_t band_elems = safe_states * grid_elems;

        (void)gpuMalloc(&raw_psi_band_, band_elems * sizeof(Wave64T));
        (void)gpuMalloc(&raw_vnl_band_, band_elems * sizeof(Wave64T));
        (void)gpuMalloc(&raw_r_wave_, band_elems * sizeof(Wave64T));
        (void)gpuMalloc(&raw_p_wave_, band_elems * sizeof(Wave64T));
        (void)gpuMalloc(&raw_vloc_wave_, grid_elems * sizeof(double));
        (void)gpuMalloc(&d_vloc_32_, grid_elems * sizeof(float));
        (void)gpuMalloc(&raw_eig_wave_, safe_states * sizeof(double));
        (void)gpuMalloc(&d_eig_32_, safe_states * sizeof(float));

        (void)gpuMalloc(&d_r_32_, band_elems * sizeof(LowT));
        (void)gpuMalloc(&d_e_32_, band_elems * sizeof(LowT));

        (void)gpuMalloc(&d_diis_coeffs_, safe_states * MAX_DIIS * sizeof(LowT));
        (void)gpuMalloc(&d_dot_partials_, safe_states * DOT_BLOCKS * 6 *
                                              sizeof(std::complex<double>));
        (void)gpuMalloc(&d_norm_partials_,
                        safe_states * DOT_BLOCKS * 2 * sizeof(double));
        (void)gpuMalloc(&raw_inv_norms_, safe_states * sizeof(double));

        // Probe CartesianWavefunctionTransposer once to record the exact block
        // state index assigned to each local GPU slot b in [0, my_max_states_).
        discover_local_state_indices(my_box, grid_elems);

        (void)gpuMemset(raw_psi_band_, 0, band_elems * sizeof(Wave64T));
        (void)gpuMemset(raw_vnl_band_, 0, band_elems * sizeof(Wave64T));
        (void)gpuMemset(raw_r_wave_, 0, band_elems * sizeof(Wave64T));
        (void)gpuMemset(raw_p_wave_, 0, band_elems * sizeof(Wave64T));
        (void)gpuMemset(d_r_32_, 0, band_elems * sizeof(LowT));
        (void)gpuMemset(d_e_32_, 0, band_elems * sizeof(LowT));
    }
    // Synchronizes device operations, frees all GPU buffers and per-block DIIS
    // histories, and releases the duplicated MPI communicator.
    ~DynamicPrecisionGpuSolver() {
        (void)gpuDeviceSynchronize();
        mg_.reset();
        transposer_32_.reset();
        transposer_64_.reset();

        for (auto &kv : block_diis_) {
            free_block_diis(kv.second);
        }
        block_diis_.clear();

        if (d_diis_coeffs_ != nullptr)
            (void)gpuFree(d_diis_coeffs_);
        if (d_dot_partials_ != nullptr)
            (void)gpuFree(d_dot_partials_);
        if (d_norm_partials_ != nullptr)
            (void)gpuFree(d_norm_partials_);
        if (raw_inv_norms_ != nullptr)
            (void)gpuFree(raw_inv_norms_);

        if (raw_psi_band_ != nullptr)
            (void)gpuFree(raw_psi_band_);
        if (raw_vnl_band_ != nullptr)
            (void)gpuFree(raw_vnl_band_);
        if (raw_r_wave_ != nullptr)
            (void)gpuFree(raw_r_wave_);
        if (raw_p_wave_ != nullptr)
            (void)gpuFree(raw_p_wave_);
        if (raw_vloc_wave_ != nullptr)
            (void)gpuFree(raw_vloc_wave_);
        if (d_vloc_32_ != nullptr)
            (void)gpuFree(d_vloc_32_);
        if (raw_eig_wave_ != nullptr)
            (void)gpuFree(raw_eig_wave_);
        if (d_eig_32_ != nullptr)
            (void)gpuFree(d_eig_32_);
        if (d_r_32_ != nullptr)
            (void)gpuFree(d_r_32_);
        if (d_e_32_ != nullptr)
            (void)gpuFree(d_e_32_);

        int finalized = 0;
        MPI_Finalized(&finalized);
        if (!finalized && comm_ != MPI_COMM_NULL) {
            MPI_Comm_free(&comm_);
        }
    }

    DynamicPrecisionGpuSolver(const DynamicPrecisionGpuSolver &) = delete;
    DynamicPrecisionGpuSolver &
    operator=(const DynamicPrecisionGpuSolver &) = delete;

    // Invalidates stored RMM-DIIS histories across all state blocks (called
    // whenever the Hamiltonian operator V_loc or stencil taps change).
    void reset_diis_history() {
        for (auto &kv : block_diis_) {
            kv.second.hist_len = 0;
        }
    }

    // Updates fine and coarse finite-difference stencil taps and resets DIIS.
    void update_stencil_taps(
        const std::vector<StencilTap<std::complex<double>>> &fine_taps_8th,
        const std::vector<std::vector<StencilTap<std::complex<double>>>>
            &coarse_taps_2nd) {
        fine_taps_ = fine_taps_8th;
        mg_->update_stencils(fine_taps_8th, coarse_taps_2nd);
        reset_diis_history();
    }

    // Uploads the global ghost-padded local potential V_loc(r) to device memory
    // in both canonical precision (`raw_vloc_wave_`) and FP32 (`d_vloc_32_`)
    // for the multigrid preconditioner, then resets RMM-DIIS histories.
    template <typename VlocT>
    void upload_local_potential(const VlocT *h_vloc_padded,
                                gpuStream_t stream = nullptr) {
        size_t grid_elems = static_cast<size_t>(Gx_) *
                            static_cast<size_t>(Gy_) * static_cast<size_t>(Gz_);
        (void)gpuMemcpyAsync(raw_vloc_wave_, h_vloc_padded,
                             grid_elems * sizeof(VlocT), gpuMemcpyHostToDevice,
                             stream);

        if constexpr (std::is_same_v<VlocT, float>) {
            (void)gpuMemcpyAsync(d_vloc_32_, h_vloc_padded,
                                 grid_elems * sizeof(float),
                                 gpuMemcpyHostToDevice, stream);
        } else {
            std::vector<float> h_v32(grid_elems);
            for (size_t i = 0; i < grid_elems; ++i) {
                h_v32.at(i) = static_cast<float>(*(h_vloc_padded + i));
            }
            (void)gpuMemcpyAsync(d_vloc_32_, h_v32.data(),
                                 grid_elems * sizeof(float),
                                 gpuMemcpyHostToDevice, stream);
            (void)gpuStreamSynchronize(stream);
        }
        (void)gpuStreamSynchronize(stream);
        reset_diis_history();
    }
    // ============================================================================
    // solve_wavefunction_block
    // ============================================================================
    // Executes one RMM-DIIS multigrid defect-correction step on a contiguous block
    // of `cur_block_states` starting at `block_state_offset`:
    //   1. Advances the per-block RMM-DIIS circular history buffer on device.
    //   2. Uploads current Rayleigh eigenvalues (`h_eig_wave`, `h_eig_32`) for the
    //      states owned by this MPI rank.
    //   3. All-to-all transposes domain-decomposed host `h_psi_block` and
    //      `h_vnl_block` into full-grid state-decomposed GPU buffers (`d_psi`,
    //      `d_vnl`).
    //   4. Invokes `run_single_defect_correction_gpu` (fine Chebyshev smoothing,
    //      reduced-precision multigrid V-cycle correction, orthogonalization,
    //      RMM-DIIS linear combination, line-minimized step, and renormalization).
    //   5. Inverse-transposes updated orbitals back to host `h_psi_block` and
    //      reduces updated eigenvalues across `comm_` via MPI_Allreduce.
    // ============================================================================
    template <typename WaveT, typename HostT, typename EigHostT>
    void solve_wavefunction_block(HostT *h_psi_block, const HostT *h_vnl_block,
                                  std::vector<EigHostT> &global_eigvals,
                                  int block_state_offset, int cur_block_states,
                                  double eig_mix_fraction = 0.7,
                                  double eig_max_step = 1.0e6,
                                  double fg_step = 1.0,
                                  gpuStream_t stream = nullptr) {
        static_assert(
            std::is_same_v<WaveT, Wave32T> || std::is_same_v<WaveT, Wave64T>,
            "WaveT must match either 32-bit or 64-bit solver precision");
        static_assert(
            std::is_same_v<HostT, WaveT> || std::is_same_v<HostT, Wave64T>,
            "HostT must be either WaveT or Canonical64T");
        using RealT = typename PrecisionTraits<WaveT>::RealT;

        assert(cur_block_states > 0 && cur_block_states <= max_block_states_);

        // 1. Advance the circular RMM-DIIS history ring buffer for this state
        //    block (rotating device pointers once MAX_DIIS = 3 is reached).
        BlockDiisState &bstate = get_or_create_block_diis(block_state_offset);
        if (bstate.hist_len < MAX_DIIS) {
            bstate.hist_len += 1;
        } else {
            void *tmp_psi = bstate.raw_hist_psi.at(0);
            LowT *tmp_r = bstate.d_hist_r.at(0);
            for (int m = 0; m < MAX_DIIS - 1; ++m) {
                size_t um = static_cast<size_t>(m);
                bstate.raw_hist_psi.at(um) = bstate.raw_hist_psi.at(um + 1);
                bstate.d_hist_r.at(um) = bstate.d_hist_r.at(um + 1);
            }
            bstate.raw_hist_psi.at(MAX_DIIS - 1) = tmp_psi;
            bstate.d_hist_r.at(MAX_DIIS - 1) = tmp_r;
            (void)gpuMemcpyAsync(
                bstate.raw_hist_psi_ptrs, bstate.raw_hist_psi.data(),
                MAX_DIIS * sizeof(void *), gpuMemcpyHostToDevice, stream);
            (void)gpuMemcpyAsync(bstate.d_hist_r_ptrs, bstate.d_hist_r.data(),
                                 MAX_DIIS * sizeof(LowT *),
                                 gpuMemcpyHostToDevice, stream);
        }

        // 2. Count active local states in this block (the trailing block may have
        //    fewer states than `max_block_states_`) and upload their eigenvalues.
        int my_active_states = 0;
        for (int b = 0; b < my_max_states_; ++b) {
            if (my_state_indices_.at(static_cast<size_t>(b)) <
                cur_block_states) {
                ++my_active_states;
            }
        }
        std::vector<RealT> h_eig_wave(
            static_cast<size_t>(std::max(1, my_max_states_)), RealT{0});
        std::vector<float> h_eig_32(
            static_cast<size_t>(std::max(1, my_max_states_)), 0.0f);
        for (int b = 0; b < my_max_states_; ++b) {
            size_t ub = static_cast<size_t>(b);
            int local_s = my_state_indices_.at(ub);
            double ev =
                (local_s < cur_block_states)
                    ? static_cast<double>(global_eigvals.at(
                          static_cast<size_t>(block_state_offset + local_s)))
                    : 0.0;
            h_eig_wave.at(ub) = static_cast<RealT>(ev);
            h_eig_32.at(ub) = static_cast<float>(ev);
        }
        RealT *d_eig_wave = reinterpret_cast<RealT *>(raw_eig_wave_);
        if (my_max_states_ > 0) {
            (void)gpuMemcpyAsync(d_eig_wave, h_eig_wave.data(),
                                 static_cast<size_t>(my_max_states_) *
                                     sizeof(RealT),
                                 gpuMemcpyHostToDevice, stream);
            (void)gpuMemcpyAsync(d_eig_32_, h_eig_32.data(),
                                 static_cast<size_t>(my_max_states_) *
                                     sizeof(float),
                                 gpuMemcpyHostToDevice, stream);
        }

        // 3. Forward all-to-all transpose of psi and V_nl |psi> from 3D domain
        //    sub-boxes on host into full-grid ghost-padded state bands on GPU.
        WaveT *d_psi = reinterpret_cast<WaveT *>(raw_psi_band_);
        WaveT *d_vnl = reinterpret_cast<WaveT *>(raw_vnl_band_);
        RmgTimer *RT1 = new RmgTimer("3-MgridSubspace: fwd transpose");
        if constexpr (std::is_same_v<WaveT, Wave32T>) {
            transposer_32_->forward_pair(h_psi_block, h_vnl_block, d_psi,
                                         d_vnl);
        } else {
            transposer_64_->forward_pair(h_psi_block, h_vnl_block, d_psi,
                                         d_vnl);
        }
        delete RT1;

        // 4. Run the defect-correction RMM-DIIS multigrid step for the active
        //    FD halo radius (4, 5, or 6).
        if (my_active_states > 0) {
            std::array<WaveT *, 3> hist_psi_typed = {
                {reinterpret_cast<WaveT *>(bstate.raw_hist_psi.at(0)),
                 reinterpret_cast<WaveT *>(bstate.raw_hist_psi.at(1)),
                 reinterpret_cast<WaveT *>(bstate.raw_hist_psi.at(2))}};
            auto launch_dc = [&](auto halo_tag) {
                constexpr int H = decltype(halo_tag)::value;
                run_single_defect_correction_gpu<WaveT, H>(
                    d_psi, d_vnl, reinterpret_cast<const RealT *>(raw_vloc_wave_),
                    d_eig_wave, d_eig_32_, h_eig_wave, h_eig_32,
                    reinterpret_cast<WaveT *>(raw_r_wave_),
                    reinterpret_cast<WaveT *>(raw_p_wave_), d_r_32_, d_e_32_,
                    hist_psi_typed, bstate.d_hist_r,
                    reinterpret_cast<WaveT *const *>(bstate.raw_hist_psi_ptrs),
                    bstate.d_hist_r_ptrs, d_diis_coeffs_, d_dot_partials_,
                    d_norm_partials_, reinterpret_cast<RealT *>(raw_inv_norms_),
                    *mg_, fine_taps_, bstate.hist_len, my_max_states_, Nx_, Ny_,
                    Nz_, Gx_, Gy_, Gz_, vel_, periodic_, eig_mix_fraction,
                    eig_max_step, fg_step, stream);
            };
            if (fd_halo_ == 4) {
                launch_dc(std::integral_constant<int, 4>{});
            } else if (fd_halo_ == 5) {
                launch_dc(std::integral_constant<int, 5>{});
            } else {
                launch_dc(std::integral_constant<int, 6>{});
            }
        }

        // 5. Inverse all-to-all transpose of updated orbitals back to 3D domain
        //    sub-boxes on host.
        RT1 = new RmgTimer("3-MgridSubspace: inv transpose");
        if constexpr (std::is_same_v<WaveT, Wave32T>) {
            transposer_32_->inverse(d_psi, h_psi_block);
        } else {
            transposer_64_->inverse(d_psi, h_psi_block);
        }
        delete RT1;

        // 6. Gather updated Rayleigh eigenvalues across ranks via MPI_Allreduce(MPI_SUM)
        //    using exact my_state_indices_.
        std::vector<double> local_block_eigs(
            static_cast<size_t>(cur_block_states), 0.0);
        for (int b = 0; b < my_max_states_; ++b) {
            int local_s = my_state_indices_.at(static_cast<size_t>(b));
            if (local_s >= 0 && local_s < cur_block_states) {
                local_block_eigs.at(static_cast<size_t>(local_s)) =
                    static_cast<double>(h_eig_wave.at(static_cast<size_t>(b)));
            }
        }
        std::vector<double> reduced_block_eigs(
            static_cast<size_t>(cur_block_states), 0.0);
        MPI_Allreduce(local_block_eigs.data(), reduced_block_eigs.data(),
                      cur_block_states, MPI_DOUBLE, MPI_SUM, comm_);
        for (int s = 0; s < cur_block_states; ++s) {
            global_eigvals.at(static_cast<size_t>(block_state_offset + s)) =
                static_cast<EigHostT>(
                    reduced_block_eigs.at(static_cast<size_t>(s)));
        }
    }
    // Accessors for block capacity, per-rank state count, and FD halo radius.
    int max_block_states() const { return max_block_states_; }

    int my_max_states() const { return my_max_states_; }

    int fd_halo() const { return fd_halo_; }

    // ============================================================================
    // accumulate_kpoint_density
    // ============================================================================
    // Transposes a block of domain-decomposed host orbitals (`h_psi_up`, and
    // optionally `h_psi_dn` for spin-polarized nspin = 2 runs) into the full-grid
    // device scratch buffers (`raw_psi_band_`, `raw_vnl_band_`), maps global
    // state occupations (`h_occ`) to this rank's local state slots, and invokes
    // ProlongGpuBatch::accumulate_kpoint to prolongate and accumulate rho(r).
    // ============================================================================
    template <typename WaveT>
    void accumulate_kpoint_density(
        const Wave64T *h_psi_up, const Wave64T *h_psi_dn,
        const double *h_occ, int cur_block_states,
        double kweight, double dv_fine, bool renormalize,
        rmg::ProlongGpuBatch *prolong, double *d_local_occ,
        gpuStream_t stream = nullptr) {
        static_assert(
            std::is_same_v<WaveT, Wave32T> || std::is_same_v<WaveT, Wave64T>,
            "WaveT must match either 32-bit or 64-bit solver precision");

        if (cur_block_states <= 0) return;

        // Reuse raw_psi_band_ and raw_vnl_band_ (idle during GetNewRho) as
        // full-grid device buffers for spin-up and spin-down orbitals.
        WaveT *d_up = reinterpret_cast<WaveT *>(raw_psi_band_);
        WaveT *d_dn = (h_psi_dn != nullptr)
                          ? reinterpret_cast<WaveT *>(raw_vnl_band_)
                          : nullptr;

        {
            RmgTimer RT_tr("GetNewRhoGpu: transpose");
            if constexpr (std::is_same_v<WaveT, Wave32T>) {
                if (h_psi_dn != nullptr) {
                    transposer_32_->forward_pair(h_psi_up, h_psi_dn, d_up, d_dn);
                } else {
                    transposer_32_->forward(h_psi_up, d_up);
                }
            } else {
                if (h_psi_dn != nullptr) {
                    transposer_64_->forward_pair(h_psi_up, h_psi_dn, d_up, d_dn);
                } else {
                    transposer_64_->forward(h_psi_up, d_up);
                }
            }
        }

        // Gather occupations for the states owned by this MPI rank (padding
        // inactive slots in the trailing block with 0.0) and launch batched
        // GPU prolongation + density accumulation.
        if (my_max_states_ > 0) {
            std::vector<double> local_occ(static_cast<size_t>(my_max_states_), 0.0);
            for (int b = 0; b < my_max_states_; ++b) {
                int local_s = my_state_indices_.at(static_cast<size_t>(b));
                if (local_s >= 0 && local_s < cur_block_states) {
                    local_occ.at(static_cast<size_t>(b)) = h_occ[local_s];
                }
            }
            (void)gpuMemcpyAsync(d_local_occ, local_occ.data(),
                                 static_cast<size_t>(my_max_states_) * sizeof(double),
                                 gpuMemcpyHostToDevice, stream);

            constexpr bool is_complex =
                !std::is_same_v<Canonical64T, double>;
            constexpr rmg::ProlongPrecision prec =
                std::is_same_v<WaveT, Wave32T> ? rmg::ProlongPrecision::FP32
                                               : rmg::ProlongPrecision::FP64;

            prolong->accumulate_kpoint(
                d_up, d_dn, d_local_occ, my_max_states_,
                kweight, dv_fine, renormalize, is_complex, prec,
                rmg::GridHalo3D{fd_halo_, fd_halo_, fd_halo_}, stream);
        }
    }

  private:
    // Probes CartesianWavefunctionTransposer once at initialization by tagging
    // each block state `s` with its integer index `s`, transposing to device,
    // and reading back one interior voxel per local slot `b` to build the exact
    // mapping `my_state_indices_[b] = s`.
    void discover_local_state_indices(const SubBox3D &my_box,
                                      size_t grid_elems) {
        my_state_indices_.assign(
            static_cast<size_t>(std::max(0, my_max_states_)), -1);
        size_t dom_elems = static_cast<size_t>(my_box.nx) *
                           static_cast<size_t>(my_box.ny) *
                           static_cast<size_t>(my_box.nz);
        std::vector<Wave64T> h_tags(static_cast<size_t>(max_block_states_) *
                                        std::max<size_t>(1, dom_elems),
                                    Wave64T{0});
        for (int s = 0; s < max_block_states_; ++s) {
            Wave64T tag_val{};
            if constexpr (std::is_same_v<Wave64T, double>) {
                tag_val = static_cast<double>(s);
            } else {
                tag_val = Wave64T(static_cast<double>(s), 0.0);
            }
            size_t base = static_cast<size_t>(s) * dom_elems;
            for (size_t i = 0; i < dom_elems; ++i) {
                h_tags.at(base + i) = tag_val;
            }
        }
        Wave64T *d_psi = reinterpret_cast<Wave64T *>(raw_psi_band_);
        transposer_64_->forward(h_tags.data(), d_psi);
        (void)gpuDeviceSynchronize();
        size_t interior_sample =
            (static_cast<size_t>(fd_halo_) * static_cast<size_t>(Gy_) +
             static_cast<size_t>(fd_halo_)) *
                static_cast<size_t>(Gz_) +
            static_cast<size_t>(fd_halo_);
        for (int b = 0; b < my_max_states_; ++b) {
            Wave64T sample{};
            (void)gpuMemcpy(&sample,
                            d_psi + static_cast<size_t>(b) * grid_elems +
                                interior_sample,
                            sizeof(Wave64T), gpuMemcpyDeviceToHost);
            double real_tag = 0.0;
            if constexpr (std::is_same_v<Wave64T, double>) {
                real_tag = sample;
            } else {
                real_tag = sample.real();
            }
            my_state_indices_.at(static_cast<size_t>(b)) =
                static_cast<int>(std::llround(real_tag));
        }
    }
    // Lazily allocates and returns the device RMM-DIIS history ring buffer
    // associated with `block_state_offset`.
    BlockDiisState &get_or_create_block_diis(int block_state_offset) {
        auto it = block_diis_.find(block_state_offset);
        if (it != block_diis_.end()) {
            return it->second;
        }
        BlockDiisState st{};
        size_t safe_states = static_cast<size_t>(std::max(1, my_max_states_));
        size_t grid_elems = static_cast<size_t>(Gx_) *
                            static_cast<size_t>(Gy_) * static_cast<size_t>(Gz_);
        size_t band_elems = safe_states * grid_elems;
        for (int m = 0; m < MAX_DIIS; ++m) {
            size_t um = static_cast<size_t>(m);
            (void)gpuMalloc(&st.raw_hist_psi.at(um),
                            band_elems * sizeof(Wave64T));
            (void)gpuMalloc(&st.d_hist_r.at(um), band_elems * sizeof(LowT));
            (void)gpuMemset(st.raw_hist_psi.at(um), 0,
                            band_elems * sizeof(Wave64T));
            (void)gpuMemset(st.d_hist_r.at(um), 0, band_elems * sizeof(LowT));
        }
        (void)gpuMalloc(&st.raw_hist_psi_ptrs, MAX_DIIS * sizeof(void *));
        (void)gpuMalloc(&st.d_hist_r_ptrs, MAX_DIIS * sizeof(LowT *));
        (void)gpuMemcpy(st.raw_hist_psi_ptrs, st.raw_hist_psi.data(),
                        MAX_DIIS * sizeof(void *), gpuMemcpyHostToDevice);
        (void)gpuMemcpy(st.d_hist_r_ptrs, st.d_hist_r.data(),
                        MAX_DIIS * sizeof(LowT *), gpuMemcpyHostToDevice);
        auto inserted = block_diis_.emplace(block_state_offset, st);
        return inserted.first->second;
    }

    // Frees all device buffers owned by a BlockDiisState entry.
    void free_block_diis(BlockDiisState &st) {
        for (int m = 0; m < MAX_DIIS; ++m) {
            size_t um = static_cast<size_t>(m);
            if (st.raw_hist_psi.at(um) != nullptr)
                (void)gpuFree(st.raw_hist_psi.at(um));
            if (st.d_hist_r.at(um) != nullptr)
                (void)gpuFree(st.d_hist_r.at(um));
        }
        if (st.raw_hist_psi_ptrs != nullptr)
            (void)gpuFree(st.raw_hist_psi_ptrs);
        if (st.d_hist_r_ptrs != nullptr)
            (void)gpuFree(st.d_hist_r_ptrs);
    }

    MPI_Comm comm_ = MPI_COMM_NULL;                                        // Duplicated grid MPI communicator
    int n_ranks_ = 0;                                                      // Total ranks in comm_
    int rank_ = 0;                                                         // This rank's ID in comm_
    int max_block_states_ = 0;                                             // Maximum states per solver block
    int my_max_states_ = 0;                                                // Full-grid states owned by this rank
    int Nx_ = 0, Ny_ = 0, Nz_ = 0;                                         // Global interior coarse-grid dimensions
    int Gx_ = 0, Gy_ = 0, Gz_ = 0;                                         // Ghost-padded global grid dimensions
    int fd_halo_ = 4;                                                      // Ghost halo radius (4, 5, or 6)
    double vel_ = 1.0;                                                     // Coarse-grid voxel volume element dV
    bool periodic_ = true;                                                 // Periodic vs. cluster boundary flag
    std::vector<int> my_state_indices_;                                    // Local slot `b` -> block state index `s`
    std::map<int, BlockDiisState> block_diis_;                             // Per-block RMM-DIIS device histories
    std::vector<StencilTap<std::complex<double>>> fine_taps_;              // Active fine-grid FD stencil taps
    std::unique_ptr<CartesianWavefunctionTransposer<Wave32T>> transposer_32_; // FP32 domain <-> state transposer
    std::unique_ptr<CartesianWavefunctionTransposer<Wave64T>> transposer_64_; // FP64 domain <-> state transposer
    std::unique_ptr<MultigridPreconditioner<LowT>> mg_;                    // Reduced-precision MG preconditioner
    void *raw_psi_band_ = nullptr;                                         // Device orbitals [my_max_states_, Gx, Gy, Gz]
    void *raw_vnl_band_ = nullptr;                                         // Device V_nl|psi> (or spin-dn psi in rho)
    void *raw_r_wave_ = nullptr;                                           // Canonical-precision residual scratch
    void *raw_p_wave_ = nullptr;                                           // Canonical-precision search/rmmres scratch
    void *raw_vloc_wave_ = nullptr;                                        // Global padded V_loc in FP64
    float *d_vloc_32_ = nullptr;                                           // Global padded V_loc in FP32
    void *raw_eig_wave_ = nullptr;                                         // Per-band Rayleigh eigenvalues (FP64)
    float *d_eig_32_ = nullptr;                                            // Per-band Rayleigh eigenvalues (FP32)
    LowT *d_r_32_ = nullptr;                                               // Reduced-precision residual for MG
    LowT *d_e_32_ = nullptr;                                               // Reduced-precision MG error correction
    LowT *d_diis_coeffs_ = nullptr;                                        // Per-band RMM-DIIS combination weights
    std::complex<double> *d_dot_partials_ = nullptr;                       // Block reduction partials for Gram matrices
    double *d_norm_partials_ = nullptr;                                    // Block reduction partials for wave norms
    void *raw_inv_norms_ = nullptr;                                        // Per-band inverse norms / line-step lambdas
};

