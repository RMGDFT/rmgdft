#pragma once

#include "gpu_solver_bridge.hpp"
#include <cstdint>
#include <mpi.h>
#include <type_traits>
#include <vector>

// ============================================================================
// vloc_gather.hpp
// ============================================================================
// Host-side MPI utility for RMGDFT's GPU RMM-DIIS multigrid eigensolver port
// (MgEigState / MgridSubspace).
//
// In RMGDFT, the effective local potential V_loc(r) (sum of ionic local
// pseudopotential, Hartree potential, and exchange-correlation potential) is
// domain-decomposed across MPI ranks on the coarse grid. Because the GPU
// solver distributes full-grid wavefunctions across state-decomposed sub-bands,
// every rank needs a complete, ghost-padded copy of V_loc(r) to upload to its
// GPU before running the batched Hamiltonian and Chebyshev smoother kernels.
// ============================================================================

// Maps C++ floating-point template types (double or float) to their
// corresponding MPI_Datatype for collective reduction.
template <typename T> inline MPI_Datatype vloc_mpi_type() {
    if constexpr (std::is_same_v<T, double>)
        return MPI_DOUBLE;
    else
        return MPI_FLOAT;
}

// ============================================================================
// gather_vloc_padded
// ============================================================================
// Assembles domain-decomposed local potential sub-boxes [my_box.nx, my_box.ny,
// my_box.nz] from all MPI ranks in `comm` into a single global, ghost-padded
// host buffer `h_vloc_padded` of dimensions:
//
//     Gx = Nx + 2 * halo
//     Gy = Ny + 2 * halo
//     Gz = Nz + 2 * halo   (Z-fastest memory layout)
//
// Parameters:
//   comm          - MPI communicator spanning the 3D domain decomposition.
//   local_vtot    - Pointer to this rank's local interior V_loc sub-box of
//                   size my_box.nx * my_box.ny * my_box.nz (Z-fastest).
//   my_box        - Global starting offsets (x0, y0, z0) and interior extents
//                   (nx, ny, nz) of this rank's sub-box.
//   Nx, Ny, Nz    - Global interior coarse-grid dimensions.
//   h_vloc_padded - Output host buffer resized to Gx * Gy * Gz and populated
//                   with the global potential plus periodic ghost layers.
//   periodic      - If true, wraps interior boundary slices across the
//                   `halo`-cell ghost regions (faces, edges, and corners).
//                   If false (CLUSTER / Dirichlet BCs), leaves halos at 0.
//   halo          - Ghost-halo width in grid cells (e.g. 4 for FD order <= 8,
//                   5 for FD order 10, 6 for FD order 12; defaults to 4).
// ============================================================================
template <typename VlocT>
inline void
gather_vloc_padded(MPI_Comm comm,
                   const VlocT *local_vtot, // Local domain sub-box [my_box.nx *
                                            // my_box.ny * my_box.nz], Z fastest
                   GpuSubBox3D my_box, int Nx, int Ny, int Nz,
                   std::vector<VlocT> &h_vloc_padded, bool periodic = true,
                   int halo = 4) {
    // Compute ghost-padded global grid dimensions.
    int Gx = Nx + 2 * halo;
    int Gy = Ny + 2 * halo;
    int Gz = Nz + 2 * halo;

    size_t total_padded = static_cast<size_t>(Gx) * static_cast<size_t>(Gy) *
                          static_cast<size_t>(Gz);
    std::vector<VlocT> local_contrib(total_padded, VlocT{0});
    h_vloc_padded.assign(total_padded, VlocT{0});

    // 1. Scatter this rank's disjoint interior sub-box into its shifted global
    //    coordinates [x0 + halo .. x0 + nx + halo - 1] (zero elsewhere).
    for (int ix = 0; ix < my_box.nx; ++ix) {
        size_t gx = static_cast<size_t>(my_box.x0 + ix + halo);
        for (int iy = 0; iy < my_box.ny; ++iy) {
            size_t gy = static_cast<size_t>(my_box.y0 + iy + halo);
            for (int iz = 0; iz < my_box.nz; ++iz) {
                size_t gz = static_cast<size_t>(my_box.z0 + iz + halo);

                size_t lidx =
                    (static_cast<size_t>(ix) * static_cast<size_t>(my_box.ny) +
                     static_cast<size_t>(iy)) *
                        static_cast<size_t>(my_box.nz) +
                    static_cast<size_t>(iz);
                size_t gidx = (gx * static_cast<size_t>(Gy) + gy) *
                                  static_cast<size_t>(Gz) +
                              gz;

                local_contrib.at(gidx) = *(local_vtot + lidx);
            }
        }
    }

    // 2. Global assembly across all domain ranks via MPI_SUM (since each rank
    //    populates a disjoint interior sub-box, summing reconstructs the full
    //    global interior potential on every rank).
    MPI_Allreduce(local_contrib.data(), h_vloc_padded.data(),
                  static_cast<int>(total_padded), vloc_mpi_type<VlocT>(),
                  MPI_SUM, comm);

    // For non-periodic (cluster/Dirichlet) boundary conditions, keep the outer
    // ghost layers zero-padded.
    if (!periodic)
        return;

    // 3. Fill `halo`-cell periodic wrap-around ghost layers using three
    //    sequential 1D sweeps (X -> Y -> Z). Expanding the transverse loop
    //    bounds on each sweep ensures all 6 faces, 12 edges, and 8 corners are
    //    populated consistently (including when `halo > N` via modulo wrapping).
    auto wrap_idx = [](int coord, int N) -> int {
        int r = coord % N;
        return (r < 0) ? (r + N) : r;
    };

    // Sweep 1: Wrap X-halos [0 .. halo - 1] and [Nx + halo .. Gx - 1] across
    // interior Y and Z coordinates (populates -X / +X faces).
    for (int gx = 0; gx < Gx; ++gx) {
        if (gx >= halo && gx < Nx + halo)
            continue;
        int src_gx = wrap_idx(gx - halo, Nx) + halo;
        for (int gy = halo; gy < Ny + halo; ++gy) {
            for (int gz = halo; gz < Nz + halo; ++gz) {
                size_t dst =
                    (static_cast<size_t>(gx) * static_cast<size_t>(Gy) +
                     static_cast<size_t>(gy)) *
                        static_cast<size_t>(Gz) +
                    static_cast<size_t>(gz);
                size_t src =
                    (static_cast<size_t>(src_gx) * static_cast<size_t>(Gy) +
                     static_cast<size_t>(gy)) *
                        static_cast<size_t>(Gz) +
                    static_cast<size_t>(gz);
                h_vloc_padded.at(dst) = h_vloc_padded.at(src);
            }
        }
    }

    // Sweep 2: Wrap Y-halos [0 .. halo - 1] and [Ny + halo .. Gy - 1] across
    // full padded X (including X-halos) and interior Z (populates -Y / +Y
    // faces and all 4 XY edges).
    for (int gx = 0; gx < Gx; ++gx) {
        for (int gy = 0; gy < Gy; ++gy) {
            if (gy >= halo && gy < Ny + halo)
                continue;
            int src_gy = wrap_idx(gy - halo, Ny) + halo;
            for (int gz = halo; gz < Nz + halo; ++gz) {
                size_t dst =
                    (static_cast<size_t>(gx) * static_cast<size_t>(Gy) +
                     static_cast<size_t>(gy)) *
                        static_cast<size_t>(Gz) +
                    static_cast<size_t>(gz);
                size_t src =
                    (static_cast<size_t>(gx) * static_cast<size_t>(Gy) +
                     static_cast<size_t>(src_gy)) *
                        static_cast<size_t>(Gz) +
                    static_cast<size_t>(gz);
                h_vloc_padded.at(dst) = h_vloc_padded.at(src);
            }
        }
    }

    // Sweep 3: Wrap Z-halos [0 .. halo - 1] and [Nz + halo .. Gz - 1] across
    // full padded X and Y (populates -Z / +Z faces, all 8 XZ/YZ edges, and
    // all 8 XYZ corners).
    for (int gx = 0; gx < Gx; ++gx) {
        for (int gy = 0; gy < Gy; ++gy) {
            for (int gz = 0; gz < Gz; ++gz) {
                if (gz >= halo && gz < Nz + halo)
                    continue;
                int src_gz = wrap_idx(gz - halo, Nz) + halo;
                size_t dst =
                    (static_cast<size_t>(gx) * static_cast<size_t>(Gy) +
                     static_cast<size_t>(gy)) *
                        static_cast<size_t>(Gz) +
                    static_cast<size_t>(gz);
                size_t src =
                    (static_cast<size_t>(gx) * static_cast<size_t>(Gy) +
                     static_cast<size_t>(gy)) *
                        static_cast<size_t>(Gz) +
                    static_cast<size_t>(src_gz);
                h_vloc_padded.at(dst) = h_vloc_padded.at(src);
            }
        }
    }
}

