// ============================================================================
// gpu_solver_bridge.hpp
// ============================================================================
// Pure C++ host interface bridging RMGDFT's C++17/20 compilation units
// (`MgridSubspace.cpp`, `GetNewRhoGpu.cu`, `Kpoint.h`) to the GPU RMM-DIIS +
// Multigrid eigensolver (`DynamicPrecisionGpuSolver`) compiled by `hipcc` /
// `nvcc` inside `Gpufuncs/gpu_solver_bridge.cu`.
//
// Design Purpose:
//   - Isolates HIP/CUDA device headers (`<<<...>>>` launches, device kernels,
//     and vendor runtime headers) behind a Pimpl (`struct Impl`) boundary so
//     host translation units include only standard C++ and MPI headers.
//   - Supports both collinear (`noncoll = false`) and 2-component noncollinear
//     spinor (`noncoll = true`) wavefunctions in FP32 (`Wave32T`) and FP64
//     (`Wave64T`) precision, as well as batched coarse-to-fine orbital
//     transposition for `ProlongGpuBatch`.
// ============================================================================

#pragma once

#include <complex>
#include <cstddef>
#include <memory>
#include <mpi.h>
#include <type_traits>
#include <vector>

namespace rmg {
class ProlongGpuBatch;
}

// ============================================================================
// compute_safe_coarse_levels
// ============================================================================
// Clamps `requested_coarse_levels` so every coarse multigrid level divides
// `(Nx0, Ny0, Nz0)` evenly by 2 and maintains at least `min_coarse_dim`
// interior grid points along every axis.
// ============================================================================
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

// 3D Cartesian MPI sub-box origin `(x0, y0, z0)` and interior extents
// `(nx, ny, nz)` on the global coarse grid `(Nx, Ny, Nz)`.
struct GpuSubBox3D {
    int x0 = 0, y0 = 0, z0 = 0;
    int nx = 0, ny = 0, nz = 0;
};

// Host-side finite-difference stencil tap descriptor `(dx, dy, dz, weight)`
// passed from `MgridSubspace.cpp` into `GpuSolverBridge`.
struct GpuStencilTap {
    int dx = 0;
    int dy = 0;
    int dz = 0;
    std::complex<double> weight{0.0, 0.0};
};

// ============================================================================
// GpuSolverBridge
// ============================================================================
// Pimpl host wrapper around `DynamicPrecisionGpuSolver<Canonical64T>`,
// instantiated for `double` (Gamma-only real orbitals) and
// `std::complex<double>` (general k-points and noncollinear spinors).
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
                    int coarsest_solve_deg = 6, bool noncoll = false);

    // Convenience `std::vector` constructor that clamps `mg_num_levels` via
    // `compute_safe_coarse_levels` and forwards pointer/count arrays to the
    // low-level constructor.
    GpuSolverBridge(
        MPI_Comm parent_comm, int max_block_states, int Nx, int Ny, int Nz,
        GpuSubBox3D my_box, int mg_num_levels,
        const std::vector<GpuStencilTap> &fine_taps_8th,
        const std::vector<std::vector<GpuStencilTap>> &coarse_taps_2nd,
        double fine_lambda_min, double fine_lambda_max, double helmholtz_shift,
        double vel = 1.0, bool periodic = true, int desired_mpi_batch = 1024,
        int pre_smooth_deg = 2, int post_smooth_deg = 2,
        int coarsest_solve_deg = 6, bool noncoll = false)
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
              coarsest_solve_deg, noncoll) {}

    ~GpuSolverBridge();

    GpuSolverBridge(const GpuSolverBridge &) = delete;
    GpuSolverBridge &operator=(const GpuSolverBridge &) = delete;

    // Accessors for configured state-block capacity and local GPU band count.
    int max_block_states() const;
    int my_max_states() const;

    // Rebuilds fine-grid and coarse-grid finite-difference stencil tables on
    // device (e.g., when k-points or lattice vectors update) and resets DIIS.
    void update_stencil_taps(const GpuStencilTap *fine_taps_8th,
                             int num_fine_taps,
                             const GpuStencilTap *const *coarse_taps_2nd,
                             const int *num_coarse_taps_per_level);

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

    // Uploads the ghost-padded full-grid local potential (`1 * Gx*Gy*Gz` for
    // collinear; `4 * Gx*Gy*Gz` `[V_uu, Re V_ud, Im V_ud, V_dd]` for
    // noncollinear) and invalidates RMM-DIIS histories.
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
    // solve_block_32 / solve_block_64
    // ========================================================================
    // Advances one block of `cur_block_states` orbitals starting at
    // `block_state_offset` through a single GPU RMM-DIIS + Multigrid
    // defect-correction iteration in FP32 (`solve_block_32`) or FP64
    // (`solve_block_64`) precision, updating `h_psi_block` and
    // `global_eigvals` in place.
    //
    // In noncollinear mode (`noncoll == true`), `h_psi_block` and `h_vnl_block`
    // hold contiguous 2-component spinors `[psi_up (pbasis), psi_dn (pbasis)]`
    // per state.
    // ========================================================================
    void solve_block_32(Wave32T *h_psi_block, const Wave32T *h_vnl_block,
                        double *global_eigvals, int total_states,
                        int block_state_offset, int cur_block_states,
                        double eig_mix_fraction = 0.7,
                        double eig_max_step = 0.25);

    void solve_block_32(Wave64T *h_psi_block, const Wave64T *h_vnl_block,
                        double *global_eigvals, int total_states,
                        int block_state_offset, int cur_block_states,
                        double eig_mix_fraction = 0.7,
                        double eig_max_step = 0.25);

    void solve_block_64(Wave64T *h_psi_block, const Wave64T *h_vnl_block,
                        double *global_eigvals, int total_states,
                        int block_state_offset, int cur_block_states,
                        double eig_mix_fraction = 0.7,
                        double eig_max_step = 0.25);

    // Convenience `std::vector<double>` overloads forwarding to the raw-pointer
    // `solve_block_{32,64}` entry points.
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

    // Compile-time precision dispatch wrapper selecting `solve_block_32` or
    // `solve_block_64` based on `KpointType`.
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
    // accumulate_kpoint_density_32 / accumulate_kpoint_density_64
    // ========================================================================
    // Batched density construction hook called by `GetNewRhoGpu.cu`:
    // all-to-all transposes coarse-grid orbitals (`h_psi_up`, and `h_psi_dn`
    // when noncollinear) onto full-grid GPU states in FP32 or FP64 precision,
    // uploads local band occupations, and invokes
    // `ProlongGpuBatch::accumulate_kpoint` on `stream`.
    // ========================================================================
    void accumulate_kpoint_density_32(
        const Wave64T *h_psi_up, const Wave64T *h_psi_dn,
        const double *h_occ, int cur_block_states,
        double kweight, double dv_fine, bool renormalize,
        rmg::ProlongGpuBatch *prolong, double *d_local_occ,
        void *stream = nullptr);

    void accumulate_kpoint_density_64(
        const Wave64T *h_psi_up, const Wave64T *h_psi_dn,
        const double *h_occ, int cur_block_states,
        double kweight, double dv_fine, bool renormalize,
        rmg::ProlongGpuBatch *prolong, double *d_local_occ,
        void *stream = nullptr);

    // Page-locks / unpins host orbital allocations (such as `orbital_storage`)
    // for zero-copy GPU DMA transfers during MPI all-to-all transposes.
    static void pin_host_memory(void *ptr, std::size_t bytes);
    static void unpin_host_memory(void *ptr);

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

