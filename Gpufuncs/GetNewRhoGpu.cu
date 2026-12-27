// ============================================================================
// GetNewRhoGpu.cu
// ============================================================================
// Batched GPU charge-density construction driver (`GetNewRhoGpu`) paired with
// RMGDFT's GPU RMM-DIIS multigrid eigensolver port (`GpuSolverBridge`).
//
// Workflow:
//   1. Lazily initializes and caches a persistent `rmg::ProlongGpuBatch`
//      instance matching the global coarse grid `(Nx, Ny, Nz)`, Bravais
//      lattice (`ibrav`), prolongation order, and 3D fine-grid MPI domain
//      decomposition.
//   2. Allocates temporary device accumulation buffers from `rmg_device_pool`
//      following strict LIFO push/pop ordering.
//   3. Iterates over all local k-points (`ct.num_kpts_pe`) and state blocks
//      (`max_block_states`), marshaling collinear or 2-component noncollinear
//      spinor orbitals (`h_up_ptr`, `h_dn_ptr`) and occupations into
//      `GpuSolverBridge::accumulate_kpoint_density_{32,64}` (matching the
//      solver's precision, MgUseDoublePrecision()).
//   4. Finalizes and all-to-all scatters the prolonged fine-grid density sub-
//      boxes (`s_prolong->finalize_and_scatter`), downloads them into `rho`,
//      releases pool buffers in reverse LIFO order, and reduces across
//      k-point sub-communicators (`pct.kpsub_comm`).
// ============================================================================

#if defined(__HIP_PLATFORM_AMD__) || defined(HIP_ENABLED) || defined(__CUDACC__) || defined(CUDA_ENABLED) || SYCL_ENABLED

#include <algorithm>
#include <complex>
#include <cstring>
#include <memory>
#include <type_traits>
#include <vector>
#include "transition.h"
#include "const.h"
#include "RmgTimer.h"
#include "rmgtypedefs.h"
#include "params.h"
#include "typedefs.h"
#include "common_prototypes.h"
#include "common_prototypes1.h"
#include "rmg_error.h"
#include "rmg_dev_allocate.h"
#include "Kpoint.h"
#include "Gpufuncs.h"
#include "gpu_solver_bridge.hpp"
#include "ProlongGpuBatch.h"
#if SYCL_ENABLED
#include "xplatform.h"
#endif

// Explicit instantiations for Gamma-only (`double`) and general k-point
// (`std::complex<double>`) orbital types.
template void GetNewRhoGpu<double>(Kpoint<double> **, double *);
template void GetNewRhoGpu<std::complex<double>>(Kpoint<std::complex<double>> **, double *);

namespace {

// Maps RMGDFT's Bravais lattice identifier (`ibrav`) to the corresponding
// `rmg::ProlongLattice` enum used by `ProlongGpuBatch`.
rmg::ProlongLattice map_rmg_ibrav_to_prolong_lattice(int ibrav) {
    switch (ibrav) {
        case HEXAGONAL:  return rmg::ProlongLattice::LATTICE_HEXAGONAL;
        case HEXAGONAL2: return rmg::ProlongLattice::LATTICE_HEXAGONAL2;
        case CUBIC_BC:   return rmg::ProlongLattice::LATTICE_CUBIC_BC;
        case CUBIC_FC:   return rmg::ProlongLattice::LATTICE_CUBIC_FC;
        default:         return rmg::ProlongLattice::LATTICE_ORTHO;
    }
}

} // namespace

// ============================================================================
// GetNewRhoGpu
// ============================================================================
// Computes the ground-state electron density `rho` (and spin/magnetization
// density components when `noncoll` is active) on the fine grid by transposing
// coarse-grid orbitals to state-decomposed GPU buffers, prolongating onto the
// fine grid, squaring/accumulating weighted by k-point weight and occupation,
// and scattering back to each MPI rank's fine-grid domain sub-box.
// ============================================================================
template <typename OrbitalType>
void GetNewRhoGpu(Kpoint<OrbitalType> **Kpts, double *rho)
{
    if (Verify("freeze_occupied", true, Kpts[0]->ControlMap)) return;

    // Fall back to the CPU/legacy path if any active k-point lacks an
    // initialized `mg_bridge` instance.
    for (int kpt = 0; kpt < ct.num_kpts_pe; ++kpt) {
        if (Kpts[kpt]->kp.kweight != 0.0 && Kpts[kpt]->mg_bridge == nullptr) {
            GetNewRhoPre(Kpts, rho);
            return;
        }
    }

    RmgTimer RT("GetNewRhoGpu batched");

    const int nstates = Kpts[0]->nstates;
    const int ratio = Rmg_G->default_FG_RATIO;
    const int P0_BASIS = Rmg_G->get_P0_BASIS(1);
    const int FP0_BASIS = Rmg_G->get_P0_BASIS(ratio);
    const bool noncoll = ct.noncoll;
    const int factor = ct.noncoll_factor * ct.noncoll_factor;

    const int Nx = Rmg_G->get_NX_GRID(1);
    const int Ny = Rmg_G->get_NY_GRID(1);
    const int Nz = Rmg_G->get_NZ_GRID(1);

    const int pex = Rmg_G->get_PE_X();
    const int pey = Rmg_G->get_PE_Y();
    const int pez = Rmg_G->get_PE_Z();
    const int n_ranks = pex * pey * pez;

    // Cache the batched GPU prolongator across SCF iterations unless grid
    // dimensions or prolongation order change.
    static int s_cached_nx = -1, s_cached_ny = -1, s_cached_nz = -1, s_cached_ord = -1;
    static std::unique_ptr<rmg::ProlongGpuBatch> s_prolong;

    if (s_cached_nx != Nx || s_cached_ny != Ny || s_cached_nz != Nz || s_cached_ord != ct.prolong_order) {
        int my_fine_box[6] = {
            2 * Rmg_G->get_PX_OFFSET(1), 2 * Rmg_G->get_PY_OFFSET(1), 2 * Rmg_G->get_PZ_OFFSET(1),
            2 * Rmg_G->get_PX0_GRID(1),  2 * Rmg_G->get_PY0_GRID(1),  2 * Rmg_G->get_PZ0_GRID(1)
        };
        std::vector<int> all_fine_boxes(6 * n_ranks);
        MPI_Allgather(my_fine_box, 6, MPI_INT, all_fine_boxes.data(), 6, MPI_INT, pct.grid_comm);

        std::vector<int> fine_dims(3 * n_ranks), fine_offs(3 * n_ranks);
        for (int r = 0; r < n_ranks; ++r) {
            fine_offs[3 * r + 0] = all_fine_boxes[6 * r + 0];
            fine_offs[3 * r + 1] = all_fine_boxes[6 * r + 1];
            fine_offs[3 * r + 2] = all_fine_boxes[6 * r + 2];
            fine_dims[3 * r + 0] = all_fine_boxes[6 * r + 3];
            fine_dims[3 * r + 1] = all_fine_boxes[6 * r + 4];
            fine_dims[3 * r + 2] = all_fine_boxes[6 * r + 5];
        }

        rmg::ProlongLattice lattice = map_rmg_ibrav_to_prolong_lattice(Rmg_L.get_ibrav_type());
        s_prolong = std::make_unique<rmg::ProlongGpuBatch>(
            ct.prolong_order, ct.cmix, lattice,
            Nx, Ny, Nz, pex, pey, pez,
            fine_dims, fine_offs, pct.grid_comm,
#if GPU_AWARE_MPI
            /*use_gpu_aware_mpi=*/true);
#else
            /*use_gpu_aware_mpi=*/false);
#endif

        s_cached_nx = Nx; s_cached_ny = Ny; s_cached_nz = Nz; s_cached_ord = ct.prolong_order;
    }

    gpuStream_t stream = 0;
    const double dv_fine = get_vel_f();
    const bool renormalize = ct.norm_conserving_pp;
    // Same precision as the multigrid solver in this step (MgUseDoublePrecision). A separate test here
    // (signed scf_accuracy, no magnetization term) let the density path run in double while the solver
    // was still in single precision, alternating the 32 and 64 bit transposers within every SCF step.
    const bool use_fp64 = MgUseDoublePrecision();

    int max_my_states = 1;
    for (int kpt = 0; kpt < ct.num_kpts_pe; ++kpt) {
        if (Kpts[kpt]->kp.kweight != 0.0) {
            max_my_states = std::max(max_my_states, Kpts[kpt]->mg_bridge->my_max_states());
        }
    }

    const size_t bucket_stride = s_prolong->get_bucket_stride();
    const size_t rho_sub_elems = static_cast<size_t>(factor) * bucket_stride;

    // Strict LIFO push: 1) d_rho_band_ (in begin_accumulation), 2) d_local_occ, 3) d_rho_sub
    s_prolong->begin_accumulation(noncoll, stream);

    double *d_local_occ = nullptr;
    double *d_rho_sub = nullptr;
    rmg_device_pool->malloc(&d_local_occ, static_cast<size_t>(max_my_states));
    rmg_device_pool->malloc(&d_rho_sub, rho_sub_elems);
    // Persistent pinned host staging buffers used when either noncollinear
    // spinor components must be unpacked or the trailing state block has fewer
    // than `max_block` states and requires zero-padding.
    static OrbitalType *s_pad_up = nullptr, *s_pad_dn = nullptr;
    static size_t s_pad_cap = 0;

    std::vector<double> block_occ;

    // Loop over all local k-points assigned to this PE and accumulate their
    // weighted orbital densities into `s_prolong`.
    for (int kpt = 0; kpt < ct.num_kpts_pe; ++kpt) {
        const double kweight = Kpts[kpt]->kp.kweight;
        if (kweight == 0.0) continue;

        auto *bridge = Kpts[kpt]->mg_bridge;
        const int max_block = bridge->max_block_states();

        const size_t req_pad = static_cast<size_t>(max_block) * P0_BASIS;
        if ((noncoll || (nstates % max_block) != 0) &&
            (req_pad > s_pad_cap || (noncoll && s_pad_dn == nullptr))) {
            if (s_pad_up) { gpuFreeHost(s_pad_up); s_pad_up = nullptr; }
            if (s_pad_dn) { gpuFreeHost(s_pad_dn); s_pad_dn = nullptr; }
            gpuMallocHost((void **)&s_pad_up, req_pad * sizeof(OrbitalType));
            if (noncoll) {
                gpuMallocHost((void **)&s_pad_dn, req_pad * sizeof(OrbitalType));
            }
            s_pad_cap = req_pad;
        }

        block_occ.resize(static_cast<size_t>(max_block));

        // Process states in blocks of `max_block` matching the transposer's
        // state-block capacity.
        for (int s0 = 0; s0 < nstates; s0 += max_block) {
            const int cur_states = std::min(max_block, nstates - s0);

            std::fill(block_occ.begin(), block_occ.end(), 0.0);
            for (int s = 0; s < cur_states; ++s) {
                block_occ[s] = Kpts[kpt]->Kstates[s0 + s].occupation[0];
            }

            const OrbitalType *h_up_ptr = nullptr;
            const OrbitalType *h_dn_ptr = nullptr;

            if (!noncoll) {
                // Collinear case: pass contiguous pinned orbital_storage directly
                // for full blocks, or copy into zero-padded pinned buffer for a
                // partial trailing block.
                if (cur_states == max_block) {
                    h_up_ptr = Kpts[kpt]->orbital_storage + static_cast<size_t>(s0) * P0_BASIS;
                } else {
                    std::memset(s_pad_up, 0, req_pad * sizeof(OrbitalType));
                    std::memcpy(s_pad_up,
                                Kpts[kpt]->orbital_storage + static_cast<size_t>(s0) * P0_BASIS,
                                static_cast<size_t>(cur_states) * P0_BASIS * sizeof(OrbitalType));
                    h_up_ptr = s_pad_up;
                }
            } else {
                // Noncollinear case: split each 2-component spinor [up | dn]
                // into separate contiguous pinned buffers `s_pad_up` and `s_pad_dn`.
                std::memset(s_pad_up, 0, req_pad * sizeof(OrbitalType));
                std::memset(s_pad_dn, 0, req_pad * sizeof(OrbitalType));
                for (int s = 0; s < cur_states; ++s) {
                    const OrbitalType *sp = Kpts[kpt]->Kstates[s0 + s].psi;
                    std::memcpy(s_pad_up + static_cast<size_t>(s) * P0_BASIS,
                                sp, P0_BASIS * sizeof(OrbitalType));
                    std::memcpy(s_pad_dn + static_cast<size_t>(s) * P0_BASIS,
                                sp + P0_BASIS, P0_BASIS * sizeof(OrbitalType));
                }
                h_up_ptr = s_pad_up;
                h_dn_ptr = s_pad_dn;
            }

            // Transpose coarse orbitals onto full-grid GPU states, prolongate to
            // the fine grid, and accumulate weighted |psi|^2 into `s_prolong`.
            if (use_fp64) {
                bridge->accumulate_kpoint_density_64(
                    h_up_ptr, h_dn_ptr, block_occ.data(), cur_states,
                    kweight, dv_fine, renormalize, s_prolong.get(), d_local_occ, stream);
            } else {
                bridge->accumulate_kpoint_density_32(
                    h_up_ptr, h_dn_ptr, block_occ.data(), cur_states,
                    kweight, dv_fine, renormalize, s_prolong.get(), d_local_occ, stream);
            }
            gpuStreamSynchronize(stream);
            MPI_Barrier(pct.grid_comm);
        }
    }

    // All-to-all scatter accumulated fine-grid density sub-boxes from state-
    // decomposed GPU buffers back to each MPI rank's 3D fine-grid sub-box.
{
    RmgTimer RT_sc("GetNewRhoGpu: scatter_alltoall");
    s_prolong->finalize_and_scatter(d_rho_sub, /*add_to_existing_rho=*/false, stream);
}

    // Copy each density/magnetization component from device to host `rho`.
    for (int c = 0; c < factor; ++c) {
        gpuMemcpyAsync(rho + static_cast<size_t>(c) * FP0_BASIS,
                       d_rho_sub + static_cast<size_t>(c) * bucket_stride,
                       FP0_BASIS * sizeof(double),
                       gpuMemcpyDeviceToHost, stream);
    }
    gpuStreamSynchronize(stream);

    // Strict reverse LIFO pop: 3) d_rho_sub, 2) d_local_occ, 1) d_rho_band_
    rmg_device_pool->free(d_rho_sub);
    rmg_device_pool->free(d_local_occ);
    s_prolong->release_accumulation_buffers();

    // Sum partial fine-grid densities across k-point/spin pool communicators.
    MPI_Allreduce(MPI_IN_PLACE, rho, FP0_BASIS * factor, MPI_DOUBLE, MPI_SUM, pct.kpsub_comm);

    // Convert [r00, m_x, m_y, r11] into RMGDFT's [n_tot, m_x, m_y, m_z] format
    // matching `GetNewRhoPre` in `GetNewRho.cpp`:
    //   rho[0] = |psi_up|^2 + |psi_dn|^2
    //   rho[3] = |psi_up|^2 - |psi_dn|^2
    if (noncoll) {
        double *rho_00 = rho;
        double *rho_11 = rho + 3 * static_cast<size_t>(FP0_BASIS);
        for (int idx = 0; idx < FP0_BASIS; ++idx) {
            double r00 = rho_00[idx];
            double r11 = rho_11[idx];
            rho_00[idx] = r00 + r11;
            rho_11[idx] = r00 - r11;
        }
    }
}

#endif

