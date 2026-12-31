// ============================================================================
// gpu_solver_bridge.cu
// ============================================================================
// HIP/CUDA translation unit implementing the Pimpl boundary (`GpuSolverBridge`)
// between RMGDFT's host C++ eigensolver (`MgridSubspace.cpp` / `GetNewRhoGpu.cu`)
// and `DynamicPrecisionGpuSolver<Canonical64T>`.
//
// Responsibilities:
//   1. Converts C-array `GpuStencilTap` descriptors into internal
//      `StencilTap<std::complex<double>>` vectors for fine and coarse grids.
//   2. Instantiates `DynamicPrecisionGpuSolver` with `noncoll` (`nspin = 1` or
//      `2`), dual-precision MPI transposers, and multigrid preconditioner levels.
//   3. Exposes FP32 (`solve_block_32`) and FP64 (`solve_block_64`) eigensolver
//      entry points, switching eigenvalue mixing to full step (`eig_mix = 1.0`)
//      once `ct.scf_accuracy < 1.0e-4` after initial SCF steps.
//   4. Exposes batched density prolongation hooks (`accumulate_kpoint_density_32`
//      and `accumulate_kpoint_density_64`) and host page-locking helpers.
// ============================================================================

#include "gpu_solver_bridge.hpp"
#include "dynamic_gpu_solver.hpp"
#include <cassert>
#include "main.h"
#include "transition.h"
#include "rmgtypedefs.h"

namespace {

// Converts a flat C array of `GpuStencilTap` descriptors into a `std::vector`
// of internal `StencilTap<std::complex<double>>` entries.
inline std::vector< StencilTap< std::complex< double > > > to_internal_taps(
    const GpuStencilTap* taps,
    int num_taps) {
    assert(num_taps >= 0);
    std::vector< StencilTap< std::complex< double > > > out;
    out.reserve(static_cast< size_t >(num_taps));
    for (int i = 0; i < num_taps; ++i) {
        const GpuStencilTap& t = *(taps + i);
        out.push_back(StencilTap< std::complex< double > >{t.dx, t.dy, t.dz, t.weight});
    }
    return out;
}

// Converts per-level C arrays of coarse-grid stencil taps (`levels 1 .. L-1`)
// into nested `std::vector` structures expected by `MultigridPreconditioner`.
inline std::vector< std::vector< StencilTap< std::complex< double > > > > to_internal_coarse_taps(
    int mg_num_levels,
    const GpuStencilTap* const* coarse_taps,
    const int* num_coarse_taps_per_level) {
    int num_coarse = (mg_num_levels > 1) ? (mg_num_levels - 1) : 0;
    std::vector< std::vector< StencilTap< std::complex< double > > > > out;
    out.reserve(static_cast< size_t >(num_coarse));
    for (int l = 0; l < num_coarse; ++l) {
        out.push_back(to_internal_taps(*(coarse_taps + l), *(num_coarse_taps_per_level + l)));
    }
    return out;
}

} // namespace

// ============================================================================
// GpuSolverBridge::Impl
// ============================================================================
// Private Pimpl payload holding the configured multigrid level count and the
// `DynamicPrecisionGpuSolver<Canonical64T>` instance.
// ============================================================================
template < typename Canonical64T >
struct GpuSolverBridge< Canonical64T >::Impl {
    int mg_num_levels = 1;
    DynamicPrecisionGpuSolver< Canonical64T > solver;

    Impl(MPI_Comm parent_comm,
         int max_block_states,
         int Nx, int Ny, int Nz,
         GpuSubBox3D my_box,
         int num_levels,
         const GpuStencilTap* fine_taps_8th,
         int num_fine_taps,
         const GpuStencilTap* const* coarse_taps_2nd,
         const int* num_coarse_taps_per_level,
         double fine_lambda_min,
         double fine_lambda_max,
         double helmholtz_shift,
         double vel,
         bool periodic,
         int desired_mpi_batch,
         int pre_smooth_deg,
         int post_smooth_deg,
         int coarsest_solve_deg,
         bool noncoll)
        : mg_num_levels(num_levels),
          solver(parent_comm, max_block_states, Nx, Ny, Nz,
                 SubBox3D{my_box.x0, my_box.y0, my_box.z0, my_box.nx, my_box.ny, my_box.nz},
                 num_levels,
                 to_internal_taps(fine_taps_8th, num_fine_taps),
                 to_internal_coarse_taps(num_levels, coarse_taps_2nd, num_coarse_taps_per_level),
                 fine_lambda_min, fine_lambda_max, helmholtz_shift,
                 vel, periodic, desired_mpi_batch, pre_smooth_deg, post_smooth_deg,
                 coarsest_solve_deg, noncoll) {}
};

// Constructs the Pimpl-wrapped GPU solver instance.
template < typename Canonical64T >
GpuSolverBridge< Canonical64T >::GpuSolverBridge(
    MPI_Comm parent_comm,
    int max_block_states,
    int Nx, int Ny, int Nz,
    GpuSubBox3D my_box,
    int mg_num_levels,
    const GpuStencilTap* fine_taps_8th,
    int num_fine_taps,
    const GpuStencilTap* const* coarse_taps_2nd,
    const int* num_coarse_taps_per_level,
    double fine_lambda_min,
    double fine_lambda_max,
    double helmholtz_shift,
    double vel,
    bool periodic,
    int desired_mpi_batch,
    int pre_smooth_deg,
    int post_smooth_deg,
    int coarsest_solve_deg,
    bool noncoll)
    : impl_(std::make_unique< Impl >(
          parent_comm, max_block_states, Nx, Ny, Nz, my_box, mg_num_levels,
          fine_taps_8th, num_fine_taps, coarse_taps_2nd, num_coarse_taps_per_level,
          fine_lambda_min, fine_lambda_max, helmholtz_shift,
          vel, periodic, desired_mpi_batch, pre_smooth_deg, post_smooth_deg,
          coarsest_solve_deg, noncoll)) {
}

template < typename Canonical64T >
GpuSolverBridge< Canonical64T >::~GpuSolverBridge() = default;

// Rebuilds fine-grid and coarse-grid finite-difference stencil taps on device
// and invalidates stored RMM-DIIS histories.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::update_stencil_taps(
    const GpuStencilTap* fine_taps_8th,
    int num_fine_taps,
    const GpuStencilTap* const* coarse_taps_2nd,
    const int* num_coarse_taps_per_level) {
    impl_->solver.update_stencil_taps(
        to_internal_taps(fine_taps_8th, num_fine_taps),
        to_internal_coarse_taps(impl_->mg_num_levels, coarse_taps_2nd, num_coarse_taps_per_level));
}

// Uploads ghost-padded FP32 local potential (`1` or `4` components) to GPU.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::upload_local_potential_32(const float* h_vloc_padded) {
    impl_->solver.upload_local_potential(h_vloc_padded);
}

// Uploads ghost-padded FP64 local potential (`1` or `4` components) to GPU.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::upload_local_potential_64(const double* h_vloc_padded) {
    impl_->solver.upload_local_potential(h_vloc_padded);
}
// Advances a block of canonical (`Wave64T`) host wavefunctions through one
// reduced-precision (`Wave32T`) GPU RMM-DIIS + Multigrid defect-correction step.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::solve_block_32(
    Wave64T* h_psi_block,
    const Wave64T* h_vnl_block,
    double* global_eigvals,
    int total_states,
    int block_state_offset,
    int cur_block_states,
    double eig_mix_fraction,
    double eig_max_step) {
    (void)eig_max_step;
    double eig_mix = (ct.scf_steps && (ct.scf_accuracy < 1.0e-4)) ? 1.0 : eig_mix_fraction;
    std::vector< double > eig_vec(global_eigvals, global_eigvals + total_states);
    impl_->solver.template solve_wavefunction_block< Wave32T >(
        h_psi_block, h_vnl_block, eig_vec,
        block_state_offset, cur_block_states, eig_mix, 1.0e6);
    for (int s = 0; s < cur_block_states; ++s) {
        int idx = block_state_offset + s;
        *(global_eigvals + idx) = eig_vec.at(static_cast< size_t >(idx));
    }
}

// Advances a block of FP32 (`Wave32T`) host wavefunctions through one
// reduced-precision (`Wave32T`) GPU RMM-DIIS + Multigrid defect-correction step.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::solve_block_32(
    Wave32T* h_psi_block,
    const Wave32T* h_vnl_block,
    double* global_eigvals,
    int total_states,
    int block_state_offset,
    int cur_block_states,
    double eig_mix_fraction,
    double eig_max_step) {
    (void)eig_max_step;
    double eig_mix = (ct.scf_steps && (ct.scf_accuracy < 1.0e-4)) ? 1.0 : eig_mix_fraction;
    std::vector< double > eig_vec(global_eigvals, global_eigvals + total_states);
    impl_->solver.template solve_wavefunction_block< Wave32T >(
        h_psi_block, h_vnl_block, eig_vec,
        block_state_offset, cur_block_states, eig_mix, 1.0e6);
    for (int s = 0; s < cur_block_states; ++s) {
        int idx = block_state_offset + s;
        *(global_eigvals + idx) = eig_vec.at(static_cast< size_t >(idx));
    }
}

// Advances a block of canonical (`Wave64T`) host wavefunctions through one
// full-precision (`Wave64T`) GPU RMM-DIIS + Multigrid defect-correction step.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::solve_block_64(
    Wave64T* h_psi_block,
    const Wave64T* h_vnl_block,
    double* global_eigvals,
    int total_states,
    int block_state_offset,
    int cur_block_states,
    double eig_mix_fraction,
    double eig_max_step) {
    (void)eig_max_step;
    std::vector< double > eig_vec(global_eigvals, global_eigvals + total_states);
    double eig_mix = (ct.scf_steps && (ct.scf_accuracy < 1.0e-4)) ? 1.0 : eig_mix_fraction;
    impl_->solver.template solve_wavefunction_block< Wave64T >(
        h_psi_block, h_vnl_block, eig_vec,
        block_state_offset, cur_block_states, eig_mix, 1.0e6);
    for (int s = 0; s < cur_block_states; ++s) {
        int idx = block_state_offset + s;
        *(global_eigvals + idx) = eig_vec.at(static_cast< size_t >(idx));
    }
}

// Returns maximum state-block capacity configured for this solver instance.
template < typename Canonical64T >
int GpuSolverBridge< Canonical64T >::max_block_states() const {
    return impl_->solver.max_block_states();
}

// Returns number of full-grid states owned by this MPI rank on device.
template < typename Canonical64T >
int GpuSolverBridge< Canonical64T >::my_max_states() const {
    return impl_->solver.my_max_states();
}

// Transposes coarse orbitals in FP32 and accumulates prolonged fine-grid
// density into `prolong` on `stream`.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::accumulate_kpoint_density_32(
    const Wave64T* h_psi_up,
    const Wave64T* h_psi_dn,
    const double* h_occ,
    int cur_block_states,
    double kweight,
    double dv_fine,
    bool renormalize,
    rmg::ProlongGpuBatch* prolong,
    double* d_local_occ,
    void* stream) {
    impl_->solver.template accumulate_kpoint_density< Wave32T >(
        h_psi_up, h_psi_dn, h_occ, cur_block_states,
        kweight, dv_fine, renormalize, prolong, d_local_occ,
        static_cast< gpuStream_t >(stream));
}

// Transposes coarse orbitals in FP64 and accumulates prolonged fine-grid
// density into `prolong` on `stream`.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::accumulate_kpoint_density_64(
    const Wave64T* h_psi_up,
    const Wave64T* h_psi_dn,
    const double* h_occ,
    int cur_block_states,
    double kweight,
    double dv_fine,
    bool renormalize,
    rmg::ProlongGpuBatch* prolong,
    double* d_local_occ,
    void* stream) {
    impl_->solver.template accumulate_kpoint_density< Wave64T >(
        h_psi_up, h_psi_dn, h_occ, cur_block_states,
        kweight, dv_fine, renormalize, prolong, d_local_occ,
        static_cast< gpuStream_t >(stream));
}

// Registers existing host allocation with the GPU driver for DMA transfers.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::pin_host_memory(void* ptr, std::size_t bytes) {
    (void)gpuHostRegister(ptr, bytes, gpuHostRegisterDefault);
}

// Unregisters a previously page-locked host allocation.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::unpin_host_memory(void* ptr) {
    (void)gpuHostUnregister(ptr);
}

// Explicit template instantiations for real (Gamma-only) and complex k-points.
template class GpuSolverBridge< double >;
template class GpuSolverBridge< std::complex< double > >;

