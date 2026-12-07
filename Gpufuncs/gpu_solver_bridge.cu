// ============================================================================
// gpu_solver_bridge.cu
// ============================================================================
// Pimpl translation-unit implementation of GpuSolverBridge<Canonical64T>,
// which isolates HIP/CUDA device headers and template instantiations from
// RMGDFT's host C++ translation units (MgridSubspace.cpp, GetNewRhoGpu.cu).
//
// Role in RMGDFT's GPU Eigensolver Stack:
//   Serves as the ABI boundary between RMGDFT's CPU-side subspace/SCF driver
//   and DynamicPrecisionGpuSolver—a GPU port of RMGDFT's CPU-based RMM-DIIS
//   multigrid eigensolver and preconditioner (MgEigState, RmmDiis, Mgrid).
//   Handles:
//     - Marshaling C-style stencil tap arrays into internal StencilTap vectors.
//     - Uploading ghost-padded local potentials (FP32 or FP64) to device memory.
//     - Dispatching dynamic-precision wavefunction block solves (FP32 early SCF,
//       FP64 tight convergence) and copying updated eigenvalues back to host.
//     - Forwarding state-decomposed wavefunctions into ProlongGpuBatch for
//       batched GPU charge-density prolongation and accumulation.
//     - Registering/unregistering page-locked host orbital buffers for fast DMA.
// ============================================================================

#include "gpu_solver_bridge.hpp"
#include "dynamic_gpu_solver.hpp"
#include <cassert>
#include "main.h"
#include "transition.h"
#include "rmgtypedefs.h"

namespace {

// Converts a flat C-style array of GpuStencilTap descriptors into the internal
// StencilTap<std::complex<double>> vector format used by the GPU solver.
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

// Converts per-level coarse 2nd-order multigrid stencil tap arrays (for levels
// 1 .. mg_num_levels - 1) into nested internal StencilTap vectors.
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
// Pimpl Storage Definition
// Holds the persistent DynamicPrecisionGpuSolver instance (which owns all
// device buffers, state-decomposed MPI sub-communicators, and multigrid
// preconditioner hierarchies) across SCF iterations for a given k-point/spin.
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
         int coarsest_solve_deg)
        : mg_num_levels(num_levels),
          solver(parent_comm, max_block_states, Nx, Ny, Nz,
                 SubBox3D{my_box.x0, my_box.y0, my_box.z0, my_box.nx, my_box.ny, my_box.nz},
                 num_levels,
                 to_internal_taps(fine_taps_8th, num_fine_taps),
                 to_internal_coarse_taps(num_levels, coarse_taps_2nd, num_coarse_taps_per_level),
                 fine_lambda_min, fine_lambda_max, helmholtz_shift,
                 vel, periodic, desired_mpi_batch, pre_smooth_deg, post_smooth_deg, coarsest_solve_deg) {}
};

// Constructs the bridge and initializes the underlying GPU RMM-DIIS solver.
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
    int coarsest_solve_deg)
    : impl_(std::make_unique< Impl >(
          parent_comm, max_block_states, Nx, Ny, Nz, my_box, mg_num_levels,
          fine_taps_8th, num_fine_taps, coarse_taps_2nd, num_coarse_taps_per_level,
          fine_lambda_min, fine_lambda_max, helmholtz_shift,
          vel, periodic, desired_mpi_batch, pre_smooth_deg, post_smooth_deg, coarsest_solve_deg)) {
}

template < typename Canonical64T >
GpuSolverBridge< Canonical64T >::~GpuSolverBridge() = default;

// Refreshes the fine-grid and coarse-grid finite-difference stencil taps on the
// GPU solver (used when cell geometry or k-point parameters are updated).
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

// Uploads the ghost-padded global local potential V_loc in FP32 precision.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::upload_local_potential_32(const float* h_vloc_padded) {
    impl_->solver.upload_local_potential(h_vloc_padded);
}

// Uploads the ghost-padded global local potential V_loc in FP64 precision.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::upload_local_potential_64(const double* h_vloc_padded) {
    impl_->solver.upload_local_potential(h_vloc_padded);
}
// ============================================================================
// Block Eigensolver Entry Points (Dynamic Precision: FP32 vs. FP64)
// Executes one RMM-DIIS multigrid defect-correction step on a contiguous block
// of `cur_block_states` starting at `block_state_offset`. Once SCF residual
// accuracy drops below 1.0e-4, full eigenvalue mixing (eig_mix = 1.0) is used.
// ============================================================================

// FP32 solver path accepting canonical FP64 host orbital and V_nl arrays.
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

// FP32 solver path accepting pre-downcast FP32 host orbital and V_nl arrays.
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

// FP64 solver path accepting canonical FP64 host orbital and V_nl arrays.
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

// Returns the maximum number of states processed per solver batch block.
template < typename Canonical64T >
int GpuSolverBridge< Canonical64T >::max_block_states() const {
    return impl_->solver.max_block_states();
}

// Returns the maximum number of full-grid states owned by this MPI rank after
// domain-to-state all-to-all transposition.
template < typename Canonical64T >
int GpuSolverBridge< Canonical64T >::my_max_states() const {
    return impl_->solver.my_max_states();
}

// ============================================================================
// Batched GPU Charge-Density Accumulation Entry Points
// Transposes a block of domain-decomposed orbitals onto full-grid states on
// the GPU and invokes ProlongGpuBatch to prolongate and accumulate rho(r).
// ============================================================================

// FP32-precision density prolongation path.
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

// FP64-precision density prolongation path.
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

// Registers host memory as page-locked (pinned) for asynchronous H2D/D2H DMA.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::pin_host_memory(void* ptr, std::size_t bytes) {
    (void)gpuHostRegister(ptr, bytes, gpuHostRegisterDefault);
}

// Unregisters previously pinned host memory.
template < typename Canonical64T >
void GpuSolverBridge< Canonical64T >::unpin_host_memory(void* ptr) {
    (void)gpuHostUnregister(ptr);
}

// Explicit template instantiations for Gamma-only (double) and k-point
// (std::complex) canonical wavefunction types.
template class GpuSolverBridge< double >;
template class GpuSolverBridge< std::complex< double > >;

