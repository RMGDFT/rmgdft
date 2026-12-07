#pragma once

#include <cassert>
#include <cstdint>
#include "xplatform.h"

// ============================================================================
// periodic_halo.hpp
// ============================================================================
// Populates periodic boundary ghost layers (faces, edges, and corners) for a
// batch of 3D scalar or complex fields stored on a ghost-padded grid.
//
// Memory Layout (per state `b` in 0 .. my_band_states - 1):
//   Total padded dimensions: Gx = Nx + 2 * HaloRadius
//                            Gy = Ny + 2 * HaloRadius
//                            Gz = Nz + 2 * HaloRadius
//   Interior domain:         gx in [HaloRadius, HaloRadius + Nx - 1]
//                            gy in [HaloRadius, HaloRadius + Ny - 1]
//                            gz in [HaloRadius, HaloRadius + Nz - 1]
//   Linear offset (Z-fastest):
//     ((b * Gx + gx) * Gy + gy) * Gz + gz
//
// Three-Sweep Algorithm (X -> Y -> Z):
//   Executing three sequential 1D periodic wraps with expanding transverse bounds
//   populates all 26 neighbor regions (6 faces, 12 edges, 8 corners) needed by
//   non-orthorhombic finite-difference stencils without redundant corner kernels:
//     1. X-sweep over interior (Ny, Nz)       -> fills -X / +X faces.
//     2. Y-sweep over padded Gx x interior Nz -> fills -Y / +Y faces + XY edges.
//     3. Z-sweep over padded (Gx, Gy)         -> fills -Z / +Z faces + XZ/YZ
//                                                edges + XYZ corners.
// ============================================================================

// ============================================================================
// Sweep 1: Periodic X wrap
// Copies the top HaloRadius X-planes [Nx .. Nx + HaloRadius - 1] into the
// lower X-halo [0 .. HaloRadius - 1] and the bottom HaloRadius interior planes
// [HaloRadius .. 2*HaloRadius - 1] into the upper X-halo [Nx + HaloRadius ..
// Nx + 2*HaloRadius - 1] across the interior (Ny, Nz) cross-section.
// ============================================================================
template <typename FieldT, int HaloRadius>
HIP_GLOBAL void fill_periodic_x_kernel(FieldT *HIP_RESTRICT field, int Nx,
                                       int Ny, int Nz, int Gx, int Gy, int Gz) {
    // Thread mapping: X -> interior iz (coalesced along Z), Y -> interior iy,
    // Z -> packed (state index `b`, halo layer offset `h` in [0, HaloRadius)).
    int iz = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int iy = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int h = static_cast<int>(blockIdx.z) % HaloRadius;
    int b = static_cast<int>(blockIdx.z) / HaloRadius;

    if (iz >= Nz || iy >= Ny)
        return;

    // Padded 3D strides (Z-fastest).
    size_t stride_y = static_cast<size_t>(Gz);
    size_t stride_x = static_cast<size_t>(Gy) * stride_y;
    size_t state_stride = static_cast<size_t>(Gx) * stride_x;

    FieldT *fb = field + static_cast<size_t>(b) * state_stride;
    size_t yz_off = static_cast<size_t>(iy + HaloRadius) * stride_y +
                    static_cast<size_t>(iz + HaloRadius);

    // Lower X-halo <- upper X-interior; Upper X-halo <- lower X-interior.
    fb[static_cast<size_t>(h) * stride_x + yz_off] =
        fb[static_cast<size_t>(Nx + h) * stride_x + yz_off];
    fb[static_cast<size_t>(Nx + HaloRadius + h) * stride_x + yz_off] =
        fb[static_cast<size_t>(HaloRadius + h) * stride_x + yz_off];
}

// ============================================================================
// Sweep 2: Periodic Y wrap
// Wraps Y-halo layers across the full padded X-extent [0 .. Gx - 1] and
// interior Z-extent [HaloRadius .. HaloRadius + Nz - 1]. Because Sweep 1
// already populated the X-halos, wrapping across full Gx automatically fills
// the 4 XY edge regions as well as the -Y / +Y faces.
// ============================================================================
template <typename FieldT, int HaloRadius>
HIP_GLOBAL void fill_periodic_y_kernel(FieldT *HIP_RESTRICT field, int Ny,
                                       int Nz, int Gx, int Gy, int Gz) {
    // Thread mapping: X -> interior iz, Y -> full padded gx in [0, Gx),
    // Z -> packed (state index `b`, halo layer offset `h` in [0, HaloRadius)).
    int iz = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int gx = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int h = static_cast<int>(blockIdx.z) % HaloRadius;
    int b = static_cast<int>(blockIdx.z) / HaloRadius;

    if (iz >= Nz || gx >= Gx)
        return;

    size_t stride_y = static_cast<size_t>(Gz);
    size_t stride_x = static_cast<size_t>(Gy) * stride_y;
    size_t state_stride = static_cast<size_t>(Gx) * stride_x;

    FieldT *fb = field + static_cast<size_t>(b) * state_stride;
    size_t xz_off = static_cast<size_t>(gx) * stride_x +
                    static_cast<size_t>(iz + HaloRadius);

    // Lower Y-halo <- upper Y-interior; Upper Y-halo <- lower Y-interior.
    fb[xz_off + static_cast<size_t>(h) * stride_y] =
        fb[xz_off + static_cast<size_t>(Ny + h) * stride_y];
    fb[xz_off + static_cast<size_t>(Ny + HaloRadius + h) * stride_y] =
        fb[xz_off + static_cast<size_t>(HaloRadius + h) * stride_y];
}
// ============================================================================
// Sweep 3: Periodic Z wrap
// Wraps Z-halo layers across the full padded (Gx, Gy) plane [0 .. Gx - 1] x
// [0 .. Gy - 1]. Because Sweeps 1 and 2 already populated the X-halos, Y-halos,
// and XY edges, wrapping across full (Gx, Gy) populates the -Z / +Z faces,
// the 8 XZ/YZ edges, and all 8 XYZ corner blocks in a single pass.
// ============================================================================
template <typename FieldT, int HaloRadius>
HIP_GLOBAL void fill_periodic_z_kernel(FieldT *HIP_RESTRICT field, int Nz,
                                       int Gx, int Gy, int Gz) {
    // Thread mapping: X -> full padded gy in [0, Gy) (coalesced along Z),
    // Y -> full padded gx in [0, Gx), Z -> packed (state `b`, halo layer `h`).
    int gy = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int gx = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int h = static_cast<int>(blockIdx.z) % HaloRadius;
    int b = static_cast<int>(blockIdx.z) / HaloRadius;

    if (gy >= Gy || gx >= Gx)
        return;

    size_t stride_y = static_cast<size_t>(Gz);
    size_t stride_x = static_cast<size_t>(Gy) * stride_y;
    size_t state_stride = static_cast<size_t>(Gx) * stride_x;

    FieldT *fb = field + static_cast<size_t>(b) * state_stride;
    size_t xy_off =
        static_cast<size_t>(gx) * stride_x + static_cast<size_t>(gy) * stride_y;

    // Lower Z-halo <- upper Z-interior; Upper Z-halo <- lower Z-interior.
    fb[xy_off + static_cast<size_t>(h)] =
        fb[xy_off + static_cast<size_t>(Nz + h)];
    fb[xy_off + static_cast<size_t>(Nz + HaloRadius + h)] =
        fb[xy_off + static_cast<size_t>(HaloRadius + h)];
}

// ============================================================================
// launch_fill_periodic_halo
// ============================================================================
// Host launcher for the 3-sweep periodic ghost exchange on `d_field`.
// All three kernels are enqueued sequentially on `stream`, so stream FIFO
// ordering guarantees Sweep 1 completes before Sweep 2 and Sweep 2 completes
// before Sweep 3 without host synchronization.
//
// Parameters:
//   d_field        - Device pointer to [my_band_states, Gx, Gy, Gz] buffer.
//   my_band_states - Number of states/bands stored contiguously in `d_field`.
//   Nx, Ny, Nz     - Interior grid dimensions (must satisfy Nx, Ny, Nz >= HaloRadius).
//   Gx, Gy, Gz     - Ghost-padded grid dimensions (must equal N{x,y,z} + 2*HaloRadius).
//   periodic       - If false (e.g. cluster/Dirichlet BC), returns immediately.
//   stream         - HIP/CUDA stream on which the three sweeps are launched.
// ============================================================================
template <typename FieldT, int HaloRadius>
inline void launch_fill_periodic_halo(FieldT *d_field, int my_band_states,
                                      int Nx, int Ny, int Nz, int Gx, int Gy,
                                      int Gz, bool periodic = true,
                                      gpuStream_t stream = nullptr) {
    if (my_band_states <= 0 || !periodic)
        return;
    assert(Gx == Nx + 2 * HaloRadius);
    assert(Gy == Ny + 2 * HaloRadius);
    assert(Gz == Nz + 2 * HaloRadius);

    // 1. X-direction periodic boundary wrap (faces)
    {
        dim3 threads(64, 4, 1);
        dim3 blocks(static_cast<unsigned int>((Nz + 63) / 64),
                    static_cast<unsigned int>((Ny + 3) / 4),
                    static_cast<unsigned int>(my_band_states * HaloRadius));
        fill_periodic_x_kernel<FieldT, HaloRadius>
            <<<blocks, threads, 0, stream>>>(d_field, Nx, Ny, Nz, Gx, Gy, Gz);
    }
    // 2. Y-direction periodic boundary wrap (faces + XY edges)
    {
        dim3 threads(64, 4, 1);
        dim3 blocks(static_cast<unsigned int>((Nz + 63) / 64),
                    static_cast<unsigned int>((Gx + 3) / 4),
                    static_cast<unsigned int>(my_band_states * HaloRadius));
        fill_periodic_y_kernel<FieldT, HaloRadius>
            <<<blocks, threads, 0, stream>>>(d_field, Ny, Nz, Gx, Gy, Gz);
    }
    // 3. Z-direction periodic boundary wrap (faces + XZ/YZ edges + XYZ corners)
    {
        dim3 threads(64, 4, 1);
        dim3 blocks(static_cast<unsigned int>((Gy + 63) / 64),
                    static_cast<unsigned int>((Gx + 3) / 4),
                    static_cast<unsigned int>(my_band_states * HaloRadius));
        fill_periodic_z_kernel<FieldT, HaloRadius>
            <<<blocks, threads, 0, stream>>>(d_field, Nz, Gx, Gy, Gz);
    }
}

