// ============================================================================
// ProlongGpuBatch.h
// ============================================================================
// Public header for `rmg::ProlongGpuBatch`, the batched GPU wavefunction
// prolongation and fine-grid charge-density accumulation engine paired with
// RMGDFT's GPU RMM-DIIS multigrid eigensolver port (`GetNewRhoGpu` /
// `DynamicPrecisionGpuSolver` / `GpuSolverBridge`).
//
// Lifecycle & Pool Discipline:
//   1. Construct once per coarse-grid geometry `(coarse_nx, coarse_ny,
//      coarse_nz)` and Bravais lattice (`ProlongLattice`), precomputing the
//      1D Vandermonde/cmix prolongation filter weights and fine-voxel -> MPI
//      rank mapping tables.
//   2. Call `begin_accumulation(noncollinear, stream)` to allocate and zero-
//      initialize the full fine-grid density accumulator `d_rho_band_` from
//      `rmg_device_pool`.
//   3. For each k-point and state block, call `accumulate_kpoint(...)` on
//      state-decomposed full-grid GPU orbitals (`d_psi_up`, optional `d_psi_dn`)
//      to prolongate onto the 2x-finer grid and accumulate occupation-weighted
//      densities.
//   4. Call `finalize_and_scatter(...)` to pack per-rank fine sub-boxes and
//      reduce/scatter them across `grid_comm_` via `MPI_Reduce_scatter_block`.
//   5. Call `release_accumulation_buffers()` to pop `d_rho_band_` back to
//      `rmg_device_pool` in strict reverse LIFO order.
// ============================================================================

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>
#include <mpi.h>

#if SYCL_ENABLED
// SYCL builds define CUDA_ENABLED and HIP_ENABLED as 0, so this test comes first.
#include <sycl/sycl.hpp>
using GpuStreamT = sycl::queue *;
#elif defined(__HIP_PLATFORM_AMD__) || defined(HIP_ENABLED)
#include <hip/hip_runtime.h>
using GpuStreamT = hipStream_t;
#elif defined(__CUDACC__) || defined(CUDA_ENABLED)
#include <cuda_runtime.h>
using GpuStreamT = cudaStream_t;
#else
using GpuStreamT = void *;
#endif

namespace rmg {

// Bravais-lattice prolongation stencil topology selector matching RMGDFT's
// `Prolong` interpolation pathways:
//   - `LATTICE_ORTHO`      : 3 separable 1D passes along X, Y, and Z.
//   - `LATTICE_HEXAGONAL`  : Coupled 2D XY pass (+ diagonal) + 1D Z pass.
//   - `LATTICE_HEXAGONAL2` : Coupled 2D XY pass (- diagonal) + 1D Z pass.
//   - `LATTICE_CUBIC_BC`   : Coupled 3D BCC octant interpolation.
//   - `LATTICE_CUBIC_FC`   : Coupled 3D FCC octant interpolation.
enum class ProlongLattice {
    LATTICE_ORTHO = 0,
    LATTICE_HEXAGONAL = 1,
    LATTICE_HEXAGONAL2 = 2,
    LATTICE_CUBIC_BC = 3,
    LATTICE_CUBIC_FC = 4
};

// Device input orbital floating-point precision selector (`float` /
// `GpuFloatComplex` vs. `double` / `GpuDoubleComplex`).
enum class ProlongPrecision {
    FP32 = 0,
    FP64 = 1
};

// Ghost-halo padding widths `(hx, hy, hz)` along each axis of the input
// state-decomposed coarse-grid orbital buffers `d_psi_up` / `d_psi_dn`.
struct GridHalo3D {
    int hx = 0;
    int hy = 0;
    int hz = 0;
};

// ============================================================================
// ProlongGpuBatch
// ============================================================================
// Manages persistent prolongation weights, fine-grid MPI domain lookup maps,
// and all-to-all scatter buffers for batched GPU density construction.
// ============================================================================
class ProlongGpuBatch {
public:
    // Initializes grid dimensions (fine grid is 2x coarse grid), builds 1D
    // fine-to-PE coordinate maps from `fine_dims` and `fine_offs`, uploads
    // Vandermonde/cmix 1D filter weights, and allocates MPI scatter buffers.
    ProlongGpuBatch(
        int order,
        double cmix,
        ProlongLattice lattice,
        int coarse_nx, int coarse_ny, int coarse_nz,
        int pex, int pey, int pez,
        const std::vector<int> &fine_dims,
        const std::vector<int> &fine_offs,
        MPI_Comm grid_comm,
        bool use_gpu_aware_mpi = true);

    ~ProlongGpuBatch();

    ProlongGpuBatch(const ProlongGpuBatch &) = delete;
    ProlongGpuBatch &operator=(const ProlongGpuBatch &) = delete;

    // Pushes `d_rho_band_` onto `rmg_device_pool` and zeroes it (sized for 1
    // scalar density component when collinear, or 4 spin-density matrix
    // components `[r00, r01_re, r01_im, r11]` when `noncollinear == true`).
    void begin_accumulation(bool noncollinear, GpuStreamT stream = nullptr);

    // Prolongates `num_states` coarse orbitals (`d_psi_up`, and `d_psi_dn`
    // for noncollinear spinors) onto the fine grid, optionally renormalizes
    // each state on the fine grid (`renormalize == true`), and accumulates
    // occupation- and k-point-weighted densities into `d_rho_band_`.
    void accumulate_kpoint(
        const void *d_psi_up,
        const void *d_psi_dn,
        const double *d_occ,
        int num_states,
        double kweight,
        double dv_fine,
        bool renormalize,
        bool is_complex,
        ProlongPrecision precision,
        GridHalo3D input_halo = GridHalo3D{4, 4, 4},
        GpuStreamT stream = nullptr);

    // Packs `d_rho_band_` into per-rank fine sub-box buckets and sums/scatters
    // them across `grid_comm_` via `MPI_Reduce_scatter_block` into `d_rho_sub`
    // (overwriting or adding into `d_rho_sub` per `add_to_existing_rho`).
    void finalize_and_scatter(
        double *d_rho_sub,
        bool add_to_existing_rho = false,
        GpuStreamT stream = nullptr);

    // Pops `d_rho_band_` from `rmg_device_pool` (must be called in reverse
    // LIFO order after freeing any subsequent pool allocations).
    void release_accumulation_buffers();

    // Accessors for per-rank padded bucket capacity and local fine-grid extents.
    size_t get_bucket_stride() const { return bucket_stride_; }
    int get_my_fine_nx() const { return my_fine_nx_; }
    int get_my_fine_ny() const { return my_fine_ny_; }
    int get_my_fine_nz() const { return my_fine_nz_; }

private:
    int order_;                                    // Polynomial prolongation order (even)
    double cmix_;                                  // High-frequency filter mixing parameter
    ProlongLattice lattice_;                       // Bravais-lattice interpolation topology
    int cnx_, cny_, cnz_;                          // Global interior coarse-grid dimensions
    int fnx_, fny_, fnz_;                          // Global interior fine-grid dimensions (2x coarse)
    int pex_, pey_, pez_;                          // 3D Cartesian MPI processor grid dimensions
    int n_ranks_, my_rank_;                        // Total ranks and local rank in grid_comm_
    MPI_Comm grid_comm_;                           // Spatial domain MPI communicator
    bool use_gpu_aware_mpi_;                       // True for device-direct MPI_Reduce_scatter_block

    int band_z0_, band_nz_;                        // Active fine-grid Z-slab range [0, fnz_)
    int cband_z0_, cband_nz_;                      // Active coarse-grid Z-slab range [0, cnz_)
    int halo_c_;                                   // Periodic coarse padding radius (order/2 + 1)
    int padded_cz0_, padded_cnz_;                  // Padded coarse Z bounds
    int my_fine_nx_, my_fine_ny_, my_fine_nz_;     // This rank's local fine-grid sub-box extents
    size_t bucket_stride_;                         // Max fine-grid sub-box volume across all ranks
    bool noncollinear_;                            // True for 2-component noncollinear spinors

    std::vector<int> fine_dims_;                   // Per-rank fine sub-box dimensions [3 * n_ranks_]
    std::vector<int> fine_offs_;                   // Per-rank fine sub-box global offsets [3 * n_ranks_]

    int *d_map_x_ = nullptr;                       // Device fine-X -> (PE_x, off_x, dim_x) table
    int *d_map_y_ = nullptr;                       // Device fine-Y -> (PE_y, off_y, dim_y) table
    int *d_map_z_ = nullptr;                       // Device fine-Z -> (PE_z, off_z, dim_z) table
    int *d_grid_rank_ = nullptr;                   // Device (PE_x, PE_y, PE_z) -> MPI rank lookup
    double *d_w1d_ = nullptr;                      // Device 1D prolongation filter weights [order_]
    double *d_rho_band_ = nullptr;                 // Pool-allocated full fine-grid density accumulator
    double *d_rho_send_ = nullptr;                 // Device send buckets [factor * n_ranks_ * bucket_stride_]
    double *d_rho_recv_ = nullptr;                 // Device receive scratch [factor * bucket_stride_]

    std::vector<double> h_rho_send_;               // Host fallback send buffer (!use_gpu_aware_mpi_)
    std::vector<double> h_rho_recv_;               // Host fallback receive buffer (!use_gpu_aware_mpi_)
};

} // namespace rmg

