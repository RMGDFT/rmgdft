#pragma once

#include <complex>
#include <cstddef>
#include <memory>
#include <mpi.h>
#include <type_traits>
#include <vector>

// ============================================================================
// gpu_solver_bridge.hpp
// ============================================================================
// Pimpl interface header for RMGDFT's GPU RMM-DIIS multigrid eigensolver and
// preconditioner port (MgEigState / RmmDiis / MgridSubspace).
//
// Purpose:
//   Provides a pure host-C++ interface (free of HIP/CUDA device headers) so
//   RMGDFT's standard C++ translation units (`MgridSubspace.cpp`,
//   `GetNewRhoGpu.cu`) can construct, configure, and invoke the GPU RMM-DIIS
//   multigrid solver (`DynamicPrecisionGpuSolver<Canonical64T>`) and batched
//   density prolongation (`ProlongGpuBatch`) across both Gamma-only (`double`)
//   and general k-point (`std::complex<double>`) calculations.
// ============================================================================

namespace rmg {
class ProlongGpuBatch;
}

// Computes the maximum safe number of 2x-coarsened multigrid levels supported
// by global interior grid dimensions `(Nx0, Ny0, Nz0)` such that every coarse
// grid remains evenly divisible by 2 at each step and has side length at least
// `min_coarse_dim` (default 6).
inline int compute_safe_coarse_levels(int Nx0, int Ny0, int Nz0,
                                      int requested_coarse_levels,
                                      int min_coarse_dim = 6) {
    int safe_coarse = 0;
    int nx = Nx0;
    int ny = Ny0;
    int nz = Nz0;

    while (safe_coarse < requested_coarse_levels) {
        if ((nx % 2 != 0) || (ny % 2 != 0) || (nz % 2 != 0)) {
            break;
        }
        int next_nx = nx / 2;
        int next_ny = ny / 2;
        int next_nz = nz / 2;
        if (next_nx < min_coarse_dim || next_ny < min_coarse_dim ||
            next_nz < min_coarse_dim) {
            break;
        }
        nx = next_nx;
        ny = next_ny;
        nz = next_nz;
        ++safe_coarse;
    }
    return safe_coarse;
}

// ABI-safe 3D interior domain sub-box descriptor for a single MPI rank.
struct GpuSubBox3D {
    int x0 = 0, y0 = 0, z0 = 0; // 0-based global interior starting offsets
    int nx = 0, ny = 0, nz = 0; // Local interior sub-box extents
};

// ABI-safe 3D finite-difference stencil tap descriptor (integer grid offset
// `(dx, dy, dz)` and complex Bloch kinetic weight).
struct GpuStencilTap {
    int dx = 0;
    int dy = 0;
    int dz = 0;
    std::complex<double> weight{0.0, 0.0};
};

// ============================================================================
// GpuSolverBridge<Canonical64T>
// ============================================================================
// Host-callable wrapper around `DynamicPrecisionGpuSolver<Canonical64T>`
// (`Canonical64T` is `double` for Gamma-only or `std::complex<double>` for
// general k-points).
// ============================================================================
template <typename Canonical64T> class GpuSolverBridge {
  public:
    using Wave32T =
        typename std::conditional_t<std::is_same_v<Canonical64T, double>, float,
                                    std::complex<float>>;
    using Wave64T = Canonical64T;

    // Low-level C-array constructor implemented in `gpu_solver_bridge.cu`.
    GpuSolverBridge(MPI_Comm parent_comm, int max_block_states, int Nx, int Ny,
                    int Nz, GpuSubBox3D my_box, int mg_num_levels,
                    const GpuStencilTap *fine_taps_8th, int num_fine_taps,
                    const GpuStencilTap *const *coarse_taps_2nd,
                    const int *num_coarse_taps_per_level,
                    double fine_lambda_min, double fine_lambda_max,
                    double helmholtz_shift, double vel = 1.0,
                    bool periodic = true, int desired_mpi_batch = 1024,
                    int pre_smooth_deg = 2, int post_smooth_deg = 2,
                    int coarsest_solve_deg = 6);

    // Convenience `std::vector` constructor that clamps `mg_num_levels` via
    // `compute_safe_coarse_levels` and marshals tap vectors to C pointers.
    GpuSolverBridge(
        MPI_Comm parent_comm, int max_block_states, int Nx, int Ny, int Nz,
        GpuSubBox3D my_box, int mg_num_levels,
        const std::vector<GpuStencilTap> &fine_taps_8th,
        const std::vector<std::vector<GpuStencilTap>> &coarse_taps_2nd,
        double fine_lambda_min, double fine_lambda_max, double helmholtz_shift,
        double vel = 1.0, bool periodic = true, int desired_mpi_batch = 1024,
        int pre_smooth_deg = 2, int post_smooth_deg = 2,
        int coarsest_solve_deg = 6)
        : GpuSolverBridge(
              parent_comm, max_block_states, Nx, Ny, Nz, my_box, mg_num_levels,
              fine_taps_8th.data(), static_cast<int>(fine_taps_8th.size()),
              [&]() {
                  mg_num_levels =
                      compute_safe_coarse_levels(Nx, Ny, Nz, mg_num_levels, 6);
                  std::vector<const GpuStencilTap *> ptrs;
                  ptrs.reserve(coarse_taps_2nd.size());
                  for (const auto &lvl : coarse_taps_2nd)
                      ptrs.push_back(lvl.data());
                  return ptrs;
              }()
                  .data(),
              [&]() {
                  std::vector<int> cnts;
                  cnts.reserve(coarse_taps_2nd.size());
                  for (const auto &lvl : coarse_taps_2nd)
                      cnts.push_back(static_cast<int>(lvl.size()));
                  return cnts;
              }()
                  .data(),
              fine_lambda_min, fine_lambda_max, helmholtz_shift, vel, periodic,
              desired_mpi_batch, pre_smooth_deg, post_smooth_deg,
              coarsest_solve_deg) {}

    ~GpuSolverBridge();

    GpuSolverBridge(const GpuSolverBridge &) = delete;
    GpuSolverBridge &operator=(const GpuSolverBridge &) = delete;

    // Accessors for maximum states per solver block and per-rank full-grid
    // states after domain-to-state all-to-all transposition.
    int max_block_states() const;
    int my_max_states() const;

    // Updates fine and coarse finite-difference stencil taps (C-array overload).
    void update_stencil_taps(const GpuStencilTap *fine_taps_8th,
                             int num_fine_taps,
                             const GpuStencilTap *const *coarse_taps_2nd,
                             const int *num_coarse_taps_per_level);

    // Updates fine and coarse finite-difference stencil taps (vector overload).
    void update_stencil_taps(
        const std::vector<GpuStencilTap> &fine_taps_8th,
        const std::vector<std::vector<GpuStencilTap>> &coarse_taps_2nd) {
        std::vector<const GpuStencilTap *> ptrs;
        std::vector<int> cnts;
        ptrs.reserve(coarse_taps_2nd.size());
        cnts.reserve(coarse_taps_2nd.size());
        for (const auto &lvl : coarse_taps_2nd) {
            ptrs.push_back(lvl.data());
            cnts.push_back(static_cast<int>(lvl.size()));
        }
        update_stencil_taps(fine_taps_8th.data(),
                            static_cast<int>(fine_taps_8th.size()), ptrs.data(),
                            cnts.data());
    }

    // Uploads the global ghost-padded local potential V_loc(r) to device memory.
    void upload_local_potential_32(const float *h_vloc_padded);
    void upload_local_potential_64(const double *h_vloc_padded);

    template <typename VlocT>
    void upload_local_potential(const VlocT *h_vloc_padded) {
        if constexpr (std::is_same_v<VlocT, float>) {
            upload_local_potential_32(h_vloc_padded);
        } else {
            upload_local_potential_64(h_vloc_padded);
        }
    }
    // ========================================================================
    // Block Eigensolver Entry Points (Dynamic Precision: FP32 vs. FP64)
    // Executes one RMM-DIIS multigrid defect-correction step on a contiguous
    // block of `cur_block_states` starting at `block_state_offset` and writes
    // the updated Rayleigh eigenvalues back into `global_eigvals`.
    // ========================================================================

    // FP32 solver path accepting pre-downcast FP32 host buffers (raw pointer).
    void solve_block_32(Wave32T *h_psi_block, const Wave32T *h_vnl_block,
                        double *global_eigvals, int total_states,
                        int block_state_offset, int cur_block_states,
                        double eig_mix_fraction = 0.7,
                        double eig_max_step = 0.25);

    // FP32 solver path accepting canonical FP64 host buffers (raw pointer).
    void solve_block_32(Wave64T *h_psi_block, const Wave64T *h_vnl_block,
                        double *global_eigvals, int total_states,
                        int block_state_offset, int cur_block_states,
                        double eig_mix_fraction = 0.7,
                        double eig_max_step = 0.25);

    // FP64 solver path accepting canonical FP64 host buffers (raw pointer).
    void solve_block_64(Wave64T *h_psi_block, const Wave64T *h_vnl_block,
                        double *global_eigvals, int total_states,
                        int block_state_offset, int cur_block_states,
                        double eig_mix_fraction = 0.7,
                        double eig_max_step = 0.25);

    // FP32 solver convenience overload accepting `std::vector<double>` (FP32 host).
    void solve_block_32(Wave32T *h_psi_block, const Wave32T *h_vnl_block,
                        std::vector<double> &global_eigvals,
                        int block_state_offset, int cur_block_states,
                        double eig_mix_fraction = 0.7,
                        double eig_max_step = 0.25) {
        solve_block_32(h_psi_block, h_vnl_block, global_eigvals.data(),
                       static_cast<int>(global_eigvals.size()),
                       block_state_offset, cur_block_states, eig_mix_fraction,
                       eig_max_step);
    }

    // FP32 solver convenience overload accepting `std::vector<double>` (FP64 host).
    void solve_block_32(Wave64T *h_psi_block, const Wave64T *h_vnl_block,
                        std::vector<double> &global_eigvals,
                        int block_state_offset, int cur_block_states,
                        double eig_mix_fraction = 0.7,
                        double eig_max_step = 0.25) {
        solve_block_32(h_psi_block, h_vnl_block, global_eigvals.data(),
                       static_cast<int>(global_eigvals.size()),
                       block_state_offset, cur_block_states, eig_mix_fraction,
                       eig_max_step);
    }

    // FP64 solver convenience overload accepting `std::vector<double>` (FP64 host).
    void solve_block_64(Wave64T *h_psi_block, const Wave64T *h_vnl_block,
                        std::vector<double> &global_eigvals,
                        int block_state_offset, int cur_block_states,
                        double eig_mix_fraction = 0.7,
                        double eig_max_step = 0.25) {
        solve_block_64(h_psi_block, h_vnl_block, global_eigvals.data(),
                       static_cast<int>(global_eigvals.size()),
                       block_state_offset, cur_block_states, eig_mix_fraction,
                       eig_max_step);
    }

    // Compile-time precision dispatcher (`Wave32T` -> `solve_block_32`,
    // `Wave64T` -> `solve_block_64`).
    template <typename KpointType>
    void solve_block(KpointType *h_psi_block, const KpointType *h_vnl_block,
                     double *global_eigvals, int total_states,
                     int block_state_offset, int cur_block_states,
                     double eig_mix_fraction = 0.7,
                     double eig_max_step = 0.25) {
        static_assert(std::is_same_v<KpointType, Wave32T> ||
                          std::is_same_v<KpointType, Wave64T>,
                      "KpointType must match either 32-bit or 64-bit type");
        if constexpr (std::is_same_v<KpointType, Wave32T>) {
            solve_block_32(h_psi_block, h_vnl_block, global_eigvals,
                           total_states, block_state_offset, cur_block_states,
                           eig_mix_fraction, eig_max_step);
        } else {
            solve_block_64(h_psi_block, h_vnl_block, global_eigvals,
                           total_states, block_state_offset, cur_block_states,
                           eig_mix_fraction, eig_max_step);
        }
    }

    // ========================================================================
    // Batched GPU Charge-Density Accumulation Entry Points
    // Transposes domain-decomposed host wavefunctions onto full-grid state
    // buffers on device and invokes `ProlongGpuBatch` to prolongate and
    // accumulate the fine-grid electron density rho(r).
    // ========================================================================

    // FP32-precision density prolongation and accumulation path.
    void accumulate_kpoint_density_32(
        const Wave64T *h_psi_up, const Wave64T *h_psi_dn,
        const double *h_occ, int cur_block_states,
        double kweight, double dv_fine, bool renormalize,
        rmg::ProlongGpuBatch *prolong, double *d_local_occ,
        void *stream = nullptr);

    // FP64-precision density prolongation and accumulation path.
    void accumulate_kpoint_density_64(
        const Wave64T *h_psi_up, const Wave64T *h_psi_dn,
        const double *h_occ, int cur_block_states,
        double kweight, double dv_fine, bool renormalize,
        rmg::ProlongGpuBatch *prolong, double *d_local_occ,
        void *stream = nullptr);

    // Registers/unregisters page-locked (pinned) host orbital buffers so
    // H2D and D2H DMA transfers can overlap with MPI_Alltoallv communication.
    static void pin_host_memory(void *ptr, std::size_t bytes);
    static void unpin_host_memory(void *ptr);

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

