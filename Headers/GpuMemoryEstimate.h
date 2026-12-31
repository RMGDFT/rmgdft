/*
 *
 * Copyright 2026 The RMG Project Developers. See the COPYRIGHT file
 * at the top-level directory of this distribution or in the current
 * directory.
 *
 * This file is part of RMG.
 * RMG is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 2 of the License, or
 * any later version.
 *
 * RMG is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
*/

#ifndef RMG_GPU_MEMORY_ESTIMATE_H
#define RMG_GPU_MEMORY_ESTIMATE_H

// Device memory of the coalesced (coalesce_type full) GPU multigrid path, per GPU. The density
// chunk rule is used by ProlongGpuBatch itself, and the estimate is printed in the memory report
// and checked against the free device memory at startup, so keep both in step with the code:
//   DynamicPrecisionGpuSolver (Headers/dynamic_gpu_solver.hpp): band buffers, RMM-DIIS history
//     (MAX_DIIS deep, one state shared by all blocks), MultigridPreconditioner.
//   CartesianWavefunctionTransposer: MPI staging shared by the 32 and 64 bit transposers.
//   ProlongGpuBatch::accumulate_kpoint: density scratch and the fine-grid density.
//   rmg::ortho: the device copy of the orbitals used by the orthogonalization.

#include <algorithm>
#include <cstddef>

namespace rmg_gpu_mem {

// Density accumulation prolongs a chunk of states per kernel launch. Small grids need several
// states per launch to fill the GPU; one state of a large fine grid already does, and more only
// multiplies the scratch memory (two full fine grids per state, three for noncollinear runs). The
// chunk is the number of states that reaches about kProlongTargetElems fine-grid points, at most
// kProlongMaxChunk.
constexpr size_t kProlongTargetElems = (size_t)32 * 1024 * 1024;
constexpr int kProlongMaxChunk = 8;

inline int prolong_state_chunk(int num_states, size_t fine_vol)
{
    size_t fv = std::max<size_t>(fine_vol, 1);
    size_t want = (kProlongTargetElems + fv - 1) / fv;
    int chunk = (int)std::min<size_t>(want, (size_t)kProlongMaxChunk);
    chunk = std::max(chunk, 1);
    return std::max(1, std::min(num_states, chunk));
}

// RMM-DIIS history depth of DynamicPrecisionGpuSolver (MAX_DIIS).
constexpr int kSolverDiisDepth = 3;

// Tiled-MM (use_cublasxt with HIP and SYCL): number of streams and largest tile, used by rmg::gemm.
constexpr int kTileStreams = 2;
constexpr int kTileSize = 5000;

// Largest device memory of the Tiled-MM buffers of one data type. There are three buffers (A, B and C),
// each with room for one tile per stream plus 20%. In the gemms of the projectors and orbitals A is any
// pair of the three dimensions, and one dimension of B and of C is the number of states.
inline size_t tile_buffer_memory(size_t pbasis, size_t num_proj, size_t num_states, size_t elem_size)
{
    const size_t t = (size_t)kTileSize;
    const size_t p = std::min(pbasis, t), k = std::min(num_proj, t), s = std::min(num_states, t);
    const size_t bc = s * std::max({p, k, s});
    const size_t a = std::max(bc, p * k);
    return (size_t)(1.2 * (double)((size_t)kTileStreams * (a + 2 * bc) * elem_size));
}

struct GpuPathMemory
{
    size_t band = 0;        // solver band buffers (psi, Vnl psi, r, p in 64 bit; r, e in 32 bit)
    size_t diis = 0;        // RMM-DIIS history (64-bit psi and 32-bit residual per depth)
    size_t mg = 0;          // multigrid preconditioner work arrays
    size_t staging = 0;     // transposer MPI staging
    size_t density = 0;     // density scratch (FP64, the larger case) and fine-grid density
    size_t ortho = 0;       // device copy of the orbitals for the orthogonalization
    size_t scaling() const { return band + diis + mg + ortho; }   // falls with more GPUs
    size_t fixed() const { return staging + density; }            // about independent of the GPU count
    size_t total() const { return scaling() + fixed(); }
};

// nx, ny, nz: global wavefunction grid. block_states: states per solver call (the first block).
// grid_ranks: MPI ranks (GPUs) sharing the wavefunction grid. fd_halo: solver halo width.
// mg_levels: multigrid levels. complex_orbitals: complex wavefunctions. noncoll: two spinors.
// max_states: orbitals in the orthogonalization copy. pbasis: local grid points of this rank.
// kpoints_per_rank: k-points on this rank (each has its own solver).
inline GpuPathMemory estimate_gpu_path_memory(int nx, int ny, int nz, int block_states, int grid_ranks,
                                              int fd_halo, int mg_levels, bool complex_orbitals, bool noncoll,
                                              int max_states, size_t pbasis, int kpoints_per_rank)
{
    GpuPathMemory m;
    const size_t W = complex_orbitals ? 16 : 8;     // 64-bit wavefunction element
    const size_t L = W / 2;                         // 32-bit element
    const size_t ns = noncoll ? 2 : 1;
    const size_t R = (size_t)std::max(grid_ranks, 1);
    const size_t nb = (size_t)std::max(block_states, 1);
    const size_t S = std::max<size_t>(1, (nb + R - 1) / R);   // states per GPU (largest rank)
    const size_t h = (size_t)fd_halo;
    const size_t G = (size_t)(nx + 2 * h) * (size_t)(ny + 2 * h) * (size_t)(nz + 2 * h);
    const size_t kp = (size_t)std::max(kpoints_per_rank, 1);

    m.band = kp * S * ns * G * (4 * W + 2 * L);
    m.diis = kp * S * ns * G * (size_t)kSolverDiisDepth * (W + L);

    size_t mg = S * ns * G * 3 * L;                  // level 0 Chebyshev and residual scratch
    size_t cx = nx, cy = ny, cz = nz;
    for (int l = 1; l < mg_levels; l++)
    {
        cx = (cx + 1) / 2; cy = (cy + 1) / 2; cz = (cz + 1) / 2;
        mg += S * ns * (cx + 2) * (cy + 2) * (cz + 2) * 2 * L;   // coarse levels have a halo of 1
    }
    m.mg = kp * mg;

    // Transposer staging (one set, shared by both precisions and all k-points), batches of up to
    // 1024 states: two slots of the domain stage (state pairs) and the band stage.
    const size_t interior = (size_t)nx * ny * nz;
    const size_t my_g = std::max<size_t>(1, interior / R);
    const size_t b_local = std::max<size_t>(1, 1024 / R);
    const size_t batch = std::min(b_local * R, nb);
    m.staging = 2 * (2 * batch * my_g + 2 * std::min(b_local, S) * interior) * W;

    // Density: scratch for a chunk of states on the fine grid (twice the wavefunction grid),
    // FP64, plus the fine-grid density itself.
    const size_t fine_vol = 8 * interior;
    const size_t chunk = (size_t)prolong_state_chunk((int)nb, fine_vol);
    m.density = (2 + (noncoll ? 1 : 0)) * chunk * fine_vol * W + (noncoll ? 4 : 1) * fine_vol * sizeof(double);

    m.ortho = (size_t)std::max(max_states, 1) * pbasis * ns * W;
    return m;
}

}  // namespace rmg_gpu_mem

#endif
