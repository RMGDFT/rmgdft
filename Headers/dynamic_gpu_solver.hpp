#pragma once

#include "GpuMemoryEstimate.h"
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
#include <cstring>
#include <map>
#include <memory>
#include <mpi.h>
#include <vector>
#include <type_traits> 
#include <tuple> 

// ============================================================================
// dynamic_gpu_solver.hpp
// ============================================================================
// Top-level GPU RMM-DIIS + Multigrid eigensolver orchestrator for RMGDFT's
// Kohn-Sham subspace solver (`MgridSubspaceBlockedGpu` / `GpuSolverBridge`),
// supporting collinear (`noncoll = false`, `nspin = 1`) and noncollinear
// spinor (`noncoll = true`, `nspin = 2`) calculations in FP32 and FP64.
//
// Responsibilities:
//   1. Manages persistent dual-precision MPI all-to-all Cartesian transposers
//      (`transposer_32_`, `transposer_64_`) converting domain-decomposed host
//      orbitals into state-decomposed full-grid GPU buffers `[my_max_states_,
//      nspin_, Gx_, Gy_, Gz_]`.
//   2. Owns the reduced-precision (`LowT`) `MultigridPreconditioner` V-cycle
//      hierarchy across `my_max_states_ * nspin_` spinor components.
//   3. Maintains per-state-block RMM-DIIS trial wavefunction and preconditioned
//      residual histories (`block_diis_`), resetting history whenever the
//      local potential or finite-difference stencil taps update.
//   4. Provides batched coarse-orbital transposition and occupation upload
//      (`accumulate_kpoint_density`) for `GetNewRhoGpu` + `ProlongGpuBatch`.
// ============================================================================

// Maps canonical host wavefunction precision (`double` or `std::complex<double>`)
// to active 32-bit/64-bit solver types (`Wave32T`, `Wave64T`), real scalar type
// (`Real64T`), and reduced-precision multigrid/Gram type (`LowT`).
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
// interleave_spinor_pair_kernel
// ============================================================================
// Packs separate `[my_states, grid_elems]` spin-up (`src_up`) and spin-down
// (`src_dn`) buffers produced by `CartesianWavefunctionTransposer::forward_pair`
// into contiguous `[my_states, 2, grid_elems]` spinor layout (`dst_spinor`).
// ============================================================================
template <typename T>
HIP_GLOBAL void interleave_spinor_pair_kernel(
    const T *HIP_RESTRICT src_up, const T *HIP_RESTRICT src_dn,
    T *HIP_RESTRICT dst_spinor, int my_states, size_t grid_elems) {
    size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    size_t total = static_cast<size_t>(my_states) * grid_elems;
    if (idx >= total)
        return;
    size_t b = idx / grid_elems;
    size_t g = idx % grid_elems;
    dst_spinor[(2 * b + 0) * grid_elems + g] = src_up[idx];
    dst_spinor[(2 * b + 1) * grid_elems + g] = src_dn[idx];
}

// ============================================================================
// deinterleave_spinor_pair_kernel
// ============================================================================
// Unpacks `[my_states, 2, grid_elems]` spinor layout (`src_spinor`) back into
// separate `[my_states, grid_elems]` spin-up (`dst_up`) and spin-down (`dst_dn`)
// buffers for reverse MPI all-to-all transposition to host memory.
// ============================================================================
template <typename T>
HIP_GLOBAL void deinterleave_spinor_pair_kernel(
    const T *HIP_RESTRICT src_spinor, T *HIP_RESTRICT dst_up,
    T *HIP_RESTRICT dst_dn, int my_states, size_t grid_elems) {
    size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    size_t total = static_cast<size_t>(my_states) * grid_elems;
    if (idx >= total)
        return;
    size_t b = idx / grid_elems;
    size_t g = idx % grid_elems;
    dst_up[idx] = src_spinor[(2 * b + 0) * grid_elems + g];
    dst_dn[idx] = src_spinor[(2 * b + 1) * grid_elems + g];
}
// ============================================================================
// DynamicPrecisionGpuSolver
// ============================================================================
// Persistent per-k-point GPU eigensolver instance encapsulating device buffers,
// RMM-DIIS history slots, multigrid preconditioner levels, and MPI state-block
// transposes.
// ============================================================================
template <typename Canonical64T> class DynamicPrecisionGpuSolver {
  public:
    using Types = DualPrecisionTypes<Canonical64T>;
    using Wave32T = typename Types::Wave32T;
    using Wave64T = typename Types::Wave64T;
    using Real64T = typename Types::Real64T;
    using LowT = typename Types::LowT;
    using LowWtT = typename Types::LowWtT;

    static constexpr int DOT_BLOCKS = 256; // Thread blocks per band for FP64 inner products
    static constexpr int MAX_DIIS = 3;     // Maximum RMM-DIIS subspace history depth
    static_assert(MAX_DIIS == rmg_gpu_mem::kSolverDiisDepth, "update GpuMemoryEstimate.h");

    // Per-state-block RMM-DIIS history ring buffer holding up to `MAX_DIIS`
    // canonical trial wavefunctions (`raw_hist_psi`) and reduced-precision
    // preconditioned residuals (`d_hist_r`), plus device pointer arrays.
    struct BlockDiisState {
        int hist_len = 0;
        std::array<void *, MAX_DIIS> raw_hist_psi = {
            {nullptr, nullptr, nullptr}};
        std::array<LowT *, MAX_DIIS> d_hist_r = {{nullptr, nullptr, nullptr}};
        void **raw_hist_psi_ptrs = nullptr;
        LowT **d_hist_r_ptrs = nullptr;
    };

    // Initializes dual-precision transposers, the multigrid preconditioner
    // hierarchy, device workspace buffers, and pinned noncollinear staging
    // buffers, then probes the exact local-to-block state index mapping.
    DynamicPrecisionGpuSolver(
        MPI_Comm parent_comm, int max_block_states, int Nx, int Ny, int Nz,
        SubBox3D my_box, int mg_num_levels,
        const std::vector<StencilTap<std::complex<double>>> &fine_taps_8th,
        const std::vector<std::vector<StencilTap<std::complex<double>>>>
            &coarse_taps_2nd,
        double fine_lambda_min, double fine_lambda_max, double helmholtz_shift,
        double vel = 1.0, bool periodic = true, int desired_mpi_batch = 1024,
        int pre_smooth_deg = 2, int post_smooth_deg = 2,
        int coarsest_solve_deg = 6, bool noncoll = false)
        : max_block_states_(max_block_states), Nx_(Nx), Ny_(Ny), Nz_(Nz),
          vel_(vel), periodic_(periodic), noncoll_(noncoll),
          nspin_(noncoll ? 2 : 1), dom_elems_(static_cast<size_t>(my_box.nx) *
                                              static_cast<size_t>(my_box.ny) *
                                              static_cast<size_t>(my_box.nz)),
          fine_taps_(fine_taps_8th) {
        MPI_Comm_dup(parent_comm, &comm_);
        MPI_Comm_size(comm_, &n_ranks_);
        MPI_Comm_rank(comm_, &rank_);

        fd_halo_ = std::max(4, ct.kohn_sham_fd_order / 2);
        Halo3D halo{fd_halo_, fd_halo_, fd_halo_};
#if GPU_AWARE_MPI
        bool use_gpu_aware_mpi = true;
#else
        bool use_gpu_aware_mpi = false;
#endif
         using TransKey = std::tuple<int, int, int, int, int, int>;
         static std::map<TransKey, std::shared_ptr<CartesianWavefunctionTransposer<Wave32T>>> s_t32_cache;
         static std::map<TransKey, std::shared_ptr<CartesianWavefunctionTransposer<Wave64T>>> s_t64_cache;
         // One set of MPI staging buffers per key, sized for Wave64T and used by both transposers.
         static std::map<TransKey, std::shared_ptr<TransposerStageShare>> s_stage_cache;
         TransKey key{max_block_states_, Nx_, Ny_, Nz_, fd_halo_, desired_mpi_batch};
         auto &stage = s_stage_cache[key];
         if (!stage) {
             stage = std::make_shared<TransposerStageShare>();
             stage->elem_bytes = std::max(sizeof(Wave64T), sizeof(Wave32T));
         }

         auto &t32 = s_t32_cache[key];
         if (!t32) {
             t32 = std::make_shared<CartesianWavefunctionTransposer<Wave32T>>(
                 comm_, max_block_states_, Nx_, Ny_, Nz_, my_box, halo,
                 desired_mpi_batch, true, use_gpu_aware_mpi, stage);
         }
         transposer_32_ = t32;

         auto &t64 = s_t64_cache[key];
         if (!t64) {
             t64 = std::make_shared<CartesianWavefunctionTransposer<Wave64T>>(
                 comm_, max_block_states_, Nx_, Ny_, Nz_, my_box, halo,
                 desired_mpi_batch, true, use_gpu_aware_mpi, stage);
         }
         transposer_64_ = t64;

        my_max_states_ = transposer_64_->my_band_states();
        Gx_ = transposer_64_->Gx();
        Gy_ = transposer_64_->Gy();
        Gz_ = transposer_64_->Gz();

        mg_ = std::make_unique<MultigridPreconditioner<LowT>>(
            my_max_states_ * nspin_, Nx_, Ny_, Nz_, mg_num_levels,
            fine_taps_8th, coarse_taps_2nd, fine_lambda_min, fine_lambda_max,
            helmholtz_shift, pre_smooth_deg, post_smooth_deg,
            coarsest_solve_deg);

        size_t safe_states = static_cast<size_t>(std::max(1, my_max_states_));
        size_t grid_elems = static_cast<size_t>(Gx_) *
                            static_cast<size_t>(Gy_) * static_cast<size_t>(Gz_);
        size_t band_elems =
            safe_states * static_cast<size_t>(nspin_) * grid_elems;
        size_t vloc_elems =
            static_cast<size_t>(noncoll_ ? 4 : 1) * grid_elems;

        (void)gpuMalloc(&raw_psi_band_, band_elems * sizeof(Wave64T));
        (void)gpuMalloc(&raw_vnl_band_, band_elems * sizeof(Wave64T));
        (void)gpuMalloc(&raw_r_wave_, band_elems * sizeof(Wave64T));
        (void)gpuMalloc(&raw_p_wave_, band_elems * sizeof(Wave64T));
        (void)gpuMalloc(&raw_vloc_wave_, vloc_elems * sizeof(double));
        (void)gpuMalloc(&d_vloc_32_, vloc_elems * sizeof(float));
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

        if (noncoll_) {
            size_t host_spin_elems =
                static_cast<size_t>(max_block_states_) *
                std::max<size_t>(1, dom_elems_);
            (void)gpuMallocHost(reinterpret_cast<void **>(&h_spinor_up_),
                                host_spin_elems * sizeof(Wave64T));
            (void)gpuMallocHost(reinterpret_cast<void **>(&h_spinor_dn_),
                                host_spin_elems * sizeof(Wave64T));
        }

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
    // Frees all persistent device workspace buffers, per-block RMM-DIIS
    // history rings, pinned host spinor staging buffers, transposers, and the
    // duplicated MPI communicator.
    ~DynamicPrecisionGpuSolver() {
        (void)gpuDeviceSynchronize();
        mg_.reset();
        transposer_32_.reset();
        transposer_64_.reset();

        if (h_spinor_up_ != nullptr)
            (void)gpuFreeHost(h_spinor_up_);
        if (h_spinor_dn_ != nullptr)
            (void)gpuFreeHost(h_spinor_dn_);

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

    // Invalidates all stored RMM-DIIS subspace histories across state blocks
    // (called whenever the Hamiltonian operator changes).
    void reset_diis_history() {
        for (auto &kv : block_diis_) {
            kv.second.hist_len = 0;
        }
    }

    // Updates fine-grid and coarse-grid finite-difference stencil taps (e.g.,
    // after lattice-vector or k-point changes) and resets DIIS histories.
    void update_stencil_taps(
        const std::vector<StencilTap<std::complex<double>>> &fine_taps_8th,
        const std::vector<std::vector<StencilTap<std::complex<double>>>>
            &coarse_taps_2nd) {
        fine_taps_ = fine_taps_8th;
        mg_->update_stencils(fine_taps_8th, coarse_taps_2nd);
        reset_diis_history();
    }

    // Uploads the ghost-padded full-grid local potential into both canonical
    // (`raw_vloc_wave_`) and reduced-precision (`d_vloc_32_`) device buffers
    // (`1 * grid_elems` for collinear; `4 * grid_elems` `[V_uu, Re V_ud,
    // Im V_ud, V_dd]` for noncollinear) and resets RMM-DIIS histories.
    template <typename VlocT>
    void upload_local_potential(const VlocT *h_vloc_padded,
                                gpuStream_t stream = nullptr) {
        size_t grid_elems = static_cast<size_t>(Gx_) *
                            static_cast<size_t>(Gy_) * static_cast<size_t>(Gz_);
        size_t vloc_elems =
            static_cast<size_t>(noncoll_ ? 4 : 1) * grid_elems;
        (void)gpuMemcpyAsync(raw_vloc_wave_, h_vloc_padded,
                             vloc_elems * sizeof(VlocT), gpuMemcpyHostToDevice,
                             stream);

        if constexpr (std::is_same_v<VlocT, float>) {
            (void)gpuMemcpyAsync(d_vloc_32_, h_vloc_padded,
                                 vloc_elems * sizeof(float),
                                 gpuMemcpyHostToDevice, stream);
        } else {
            std::vector<float> h_v32(vloc_elems);
            for (size_t i = 0; i < vloc_elems; ++i) {
                h_v32.at(i) = static_cast<float>(*(h_vloc_padded + i));
            }
            (void)gpuMemcpyAsync(d_vloc_32_, h_v32.data(),
                                 vloc_elems * sizeof(float),
                                 gpuMemcpyHostToDevice, stream);
            (void)gpuStreamSynchronize(stream);
        }
        (void)gpuStreamSynchronize(stream);
        reset_diis_history();
    }
    // ========================================================================
    // solve_wavefunction_block
    // ========================================================================
    // Executes one RMM-DIIS + Multigrid defect-correction step for a block of
    // `cur_block_states` orbitals starting at `block_state_offset`:
    //   1. Advances the per-block RMM-DIIS ring buffer (`bstate.hist_len`,
    //      rotating pointers once `MAX_DIIS` slots are populated).
    //   2. Uploads per-state eigenvalues (`h_eig_wave`, `h_eig_32`) for the
    //      bands owned by this rank (`my_state_indices_`).
    //   3. All-to-all transposes domain-decomposed `h_psi_block` and
    //      `h_vnl_block` onto full-grid GPU buffers (`d_psi`, `d_vnl`),
    //      interleaving spin-up and spin-down components when `noncoll_ == true`.
    //   4. Runs `run_single_defect_correction_gpu` across `my_max_states_`
    //      bands (`nspin_ = 1` or `2`) on `stream`.
    //   5. All-to-all transposes updated wavefunctions back to `h_psi_block`
    //      and reduces updated eigenvalues across `comm_` via `MPI_Allreduce`.
    // ========================================================================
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

        // 1. Advance or rotate the per-block RMM-DIIS ring buffer.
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

        // 2. Gather and upload eigenvalues for the states owned by this MPI rank.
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

        // 3. Forward MPI all-to-all transpose from spatial domain to full-grid GPU states.
        size_t grid_elems = static_cast<size_t>(Gx_) *
                            static_cast<size_t>(Gy_) * static_cast<size_t>(Gz_);
        WaveT *d_psi = reinterpret_cast<WaveT *>(raw_psi_band_);
        WaveT *d_vnl = reinterpret_cast<WaveT *>(raw_vnl_band_);

        RmgTimer *RT1 = new RmgTimer("3-MgridSubspace: fwd transpose");
        if (!noncoll_) {
            if constexpr (std::is_same_v<WaveT, Wave32T>) {
                transposer_32_->forward_pair(h_psi_block, h_vnl_block, d_psi,
                                             d_vnl);
            } else {
                transposer_64_->forward_pair(h_psi_block, h_vnl_block, d_psi,
                                             d_vnl);
            }
        } else {
            // Unpack [cur_block_states, 2, dom_elems_] spinors into separate
            // pinned buffers, transpose via forward_pair, and interleave to [my_states, 2, grid_elems].
            HostT *h_up = reinterpret_cast<HostT *>(h_spinor_up_);
            HostT *h_dn = reinterpret_cast<HostT *>(h_spinor_dn_);
            WaveT *d_tmp_up = reinterpret_cast<WaveT *>(raw_r_wave_);
            WaveT *d_tmp_dn = reinterpret_cast<WaveT *>(raw_p_wave_);
            int thr = 256;
            int blk = static_cast<int>(
                (static_cast<size_t>(std::max(1, my_max_states_)) * grid_elems +
                 thr - 1) /
                thr);

            for (int s = 0; s < cur_block_states; ++s) {
                const HostT *src_s =
                    h_psi_block + static_cast<size_t>(s) * 2 * dom_elems_;
                std::memcpy(h_up + static_cast<size_t>(s) * dom_elems_, src_s,
                            dom_elems_ * sizeof(HostT));
                std::memcpy(h_dn + static_cast<size_t>(s) * dom_elems_,
                            src_s + dom_elems_, dom_elems_ * sizeof(HostT));
            }
            if constexpr (std::is_same_v<WaveT, Wave32T>) {
                transposer_32_->forward_pair(h_up, h_dn, d_tmp_up, d_tmp_dn);
            } else {
                transposer_64_->forward_pair(h_up, h_dn, d_tmp_up, d_tmp_dn);
            }
            if (my_max_states_ > 0) {
                interleave_spinor_pair_kernel<WaveT><<<blk, thr, 0, stream>>>(
                    d_tmp_up, d_tmp_dn, d_psi, my_max_states_, grid_elems);
            }

            for (int s = 0; s < cur_block_states; ++s) {
                const HostT *src_s =
                    h_vnl_block + static_cast<size_t>(s) * 2 * dom_elems_;
                std::memcpy(h_up + static_cast<size_t>(s) * dom_elems_, src_s,
                            dom_elems_ * sizeof(HostT));
                std::memcpy(h_dn + static_cast<size_t>(s) * dom_elems_,
                            src_s + dom_elems_, dom_elems_ * sizeof(HostT));
            }
            if constexpr (std::is_same_v<WaveT, Wave32T>) {
                transposer_32_->forward_pair(h_up, h_dn, d_tmp_up, d_tmp_dn);
            } else {
                transposer_64_->forward_pair(h_up, h_dn, d_tmp_up, d_tmp_dn);
            }
            if (my_max_states_ > 0) {
                interleave_spinor_pair_kernel<WaveT><<<blk, thr, 0, stream>>>(
                    d_tmp_up, d_tmp_dn, d_vnl, my_max_states_, grid_elems);
            }
        }
        delete RT1;
        // 4. Execute one RMM-DIIS + Multigrid defect-correction step on active bands.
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
                    eig_max_step, fg_step, stream, nspin_);
            };
            if (fd_halo_ == 4) {
                launch_dc(std::integral_constant<int, 4>{});
            } else if (fd_halo_ == 5) {
                launch_dc(std::integral_constant<int, 5>{});
            } else {
                launch_dc(std::integral_constant<int, 6>{});
            }
        }

        // 5. Inverse MPI all-to-all transpose back to domain-decomposed host memory.
        RT1 = new RmgTimer("3-MgridSubspace: inv transpose");
        if (!noncoll_) {
            if constexpr (std::is_same_v<WaveT, Wave32T>) {
                transposer_32_->inverse(d_psi, h_psi_block);
            } else {
                transposer_64_->inverse(d_psi, h_psi_block);
            }
        } else {
            HostT *h_up = reinterpret_cast<HostT *>(h_spinor_up_);
            HostT *h_dn = reinterpret_cast<HostT *>(h_spinor_dn_);
            WaveT *d_tmp_up = reinterpret_cast<WaveT *>(raw_r_wave_);
            WaveT *d_tmp_dn = reinterpret_cast<WaveT *>(raw_p_wave_);
            if (my_max_states_ > 0) {
                int thr = 256;
                int blk = static_cast<int>(
                    (static_cast<size_t>(my_max_states_) * grid_elems + thr - 1) /
                    thr);
                deinterleave_spinor_pair_kernel<WaveT><<<blk, thr, 0, stream>>>(
                    d_psi, d_tmp_up, d_tmp_dn, my_max_states_, grid_elems);
            }
            if constexpr (std::is_same_v<WaveT, Wave32T>) {
                transposer_32_->inverse(d_tmp_up, h_up);
                transposer_32_->inverse(d_tmp_dn, h_dn);
            } else {
                transposer_64_->inverse(d_tmp_up, h_up);
                transposer_64_->inverse(d_tmp_dn, h_dn);
            }
            for (int s = 0; s < cur_block_states; ++s) {
                HostT *dst_s =
                    h_psi_block + static_cast<size_t>(s) * 2 * dom_elems_;
                std::memcpy(dst_s, h_up + static_cast<size_t>(s) * dom_elems_,
                            dom_elems_ * sizeof(HostT));
                std::memcpy(dst_s + dom_elems_,
                            h_dn + static_cast<size_t>(s) * dom_elems_,
                            dom_elems_ * sizeof(HostT));
            }
        }
        delete RT1;

        // 6. Gather updated eigenvalues across ranks via MPI_Allreduce(MPI_SUM)
        // using exact my_state_indices_.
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
    // Accessors for block capacity, per-rank state count, FD halo radius, and
    // noncollinear spinor mode.
    int max_block_states() const { return max_block_states_; }

    int my_max_states() const { return my_max_states_; }

    int fd_halo() const { return fd_halo_; }

    bool noncoll() const { return noncoll_; }

    // ========================================================================
    // accumulate_kpoint_density
    // ========================================================================
    // Transposes a block of coarse-grid orbitals (`h_psi_up`, and `h_psi_dn`
    // when noncollinear) onto full-grid GPU buffers, uploads occupations for
    // the bands assigned to this rank (`my_state_indices_`), and invokes
    // `ProlongGpuBatch::accumulate_kpoint` to prolongate onto the fine grid and
    // accumulate occupation-weighted charge/spin density.
    // ========================================================================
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
            // The source is a local host vector: wait for the copy before it goes out of scope.
            (void)gpuStreamSynchronize(stream);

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
    // Performs a one-time sentinel transpose during construction to determine
    // which block state index `s` in `[0, max_block_states_)` lands in each
    // local GPU slot `b` in `[0, my_max_states_)`.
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

    // Lazily allocates and registers device history buffers and pointer arrays.
    // One state serves every block: the history is reset at the start of each
    // solver call (update_stencil_taps, upload_local_potential) and each call
    // solves a single block, so a block never sees another block's history.
    // Keeping one state per block offset multiplied the history memory by the
    // number of blocks for nothing. Sized for the largest block (my_max_states_).
    BlockDiisState &get_or_create_block_diis(int block_state_offset) {
        (void)block_state_offset;
        constexpr int kSharedKey = 0;
        auto it = block_diis_.find(kSharedKey);
        if (it != block_diis_.end()) {
            return it->second;
        }
        BlockDiisState st{};
        size_t safe_states = static_cast<size_t>(std::max(1, my_max_states_));
        size_t grid_elems = static_cast<size_t>(Gx_) *
                            static_cast<size_t>(Gy_) * static_cast<size_t>(Gz_);
        size_t band_elems =
            safe_states * static_cast<size_t>(nspin_) * grid_elems;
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
        auto inserted = block_diis_.emplace(kSharedKey, st);
        return inserted.first->second;
    }

    // Frees device history buffers associated with a single `BlockDiisState`.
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

    MPI_Comm comm_ = MPI_COMM_NULL;                            // Duplicated spatial grid communicator
    int n_ranks_ = 0;                                          // Number of ranks in comm_
    int rank_ = 0;                                             // Local rank in comm_
    int max_block_states_ = 0;                                 // Max states per solver block
    int my_max_states_ = 0;                                    // States assigned to this rank
    int Nx_ = 0, Ny_ = 0, Nz_ = 0;                             // Global interior coarse grid dimensions
    int Gx_ = 0, Gy_ = 0, Gz_ = 0;                             // Ghost-padded coarse grid dimensions
    int fd_halo_ = 4;                                          // Finite-difference halo radius
    double vel_ = 1.0;                                         // Coarse-grid voxel volume element
    bool periodic_ = true;                                     // True for periodic boundary conditions
    bool noncoll_ = false;                                     // True for 2-component noncollinear spinors
    int nspin_ = 1;                                            // 1 for collinear, 2 for noncollinear
    size_t dom_elems_ = 0;                                     // Local MPI sub-box voxel count
    void *h_spinor_up_ = nullptr;                              // Pinned host spin-up staging buffer
    void *h_spinor_dn_ = nullptr;                              // Pinned host spin-down staging buffer
    std::vector<int> my_state_indices_;                        // Local GPU slot -> block state index map
    std::map<int, BlockDiisState> block_diis_;                 // Per-block RMM-DIIS history map
    std::vector<StencilTap<std::complex<double>>> fine_taps_;  // Active fine-grid FD stencil taps
    std::shared_ptr<CartesianWavefunctionTransposer<Wave32T>> transposer_32_;
    std::shared_ptr<CartesianWavefunctionTransposer<Wave64T>> transposer_64_;
    std::unique_ptr<MultigridPreconditioner<LowT>> mg_;        // Reduced-precision MG preconditioner
    void *raw_psi_band_ = nullptr;                             // Active wavefunction buffer [my_states, nspin, G]
    void *raw_vnl_band_ = nullptr;                             // Nonlocal potential buffer [my_states, nspin, G]
    void *raw_r_wave_ = nullptr;                               // Canonical residual / scratch buffer
    void *raw_p_wave_ = nullptr;                               // Chebyshev search direction / scratch buffer
    void *raw_vloc_wave_ = nullptr;                            // Canonical local potential [1 or 4, G]
    float *d_vloc_32_ = nullptr;                               // FP32 local potential [1 or 4, G]
    void *raw_eig_wave_ = nullptr;                             // Canonical per-state eigenvalues
    float *d_eig_32_ = nullptr;                                // FP32 per-state eigenvalues
    LowT *d_r_32_ = nullptr;                                   // Reduced-precision residual buffer
    LowT *d_e_32_ = nullptr;                                   // Reduced-precision MG error correction buffer
    LowT *d_diis_coeffs_ = nullptr;                            // Device RMM-DIIS linear combination weights
    std::complex<double> *d_dot_partials_ = nullptr;           // FP64 Gram/dot reduction partials
    double *d_norm_partials_ = nullptr;                        // FP64 norm reduction partials
    void *raw_inv_norms_ = nullptr;                            // Per-state inverse norms / step lengths
};

