#pragma once

#include <algorithm>
#include <array>
#include <memory>
#include <cassert>
#include <complex>
#include <cstdint>
#include <cstring>
#include <mpi.h>
#include <type_traits>
#include <vector>
#include "rmgtypedefs.h"
#include "xplatform.h"

// ============================================================================
// cartesian_transposer.hpp
// ============================================================================
// Parallel MPI + GPU all-to-all transposer for RMGDFT's GPU RMM-DIIS multigrid
// eigensolver and preconditioner port (MgEigState / RmmDiis / MgridSubspace).
//
// Decomposition Transformation:
//   - Host layout (domain-decomposed): Each MPI rank stores all `total_states`
//     orbitals restricted to its local 3D Cartesian sub-box [nx, ny, nz]
//     (Z-fastest, packed in peer-ordered state blocks).
//   - GPU layout (state-decomposed): Each MPI rank stores a contiguous subset
//     of `my_band_states()` orbitals across the full global 3D grid padded with
//     ghost layers [Gx, Gy, Gz] = [Nx + 2*hx, Ny + 2*hy, Nz + 2*hz].
//
// Transport & Pipelining:
//   - Supports both GPU-aware MPI (direct device-buffer `MPI_Alltoallv` with
//     2-slot double-buffered H2D/D2H transfers and scatter/gather kernels) and
//     a host-staged fallback (`gpu_aware_mpi = false`) using pinned host staging
//     buffers when GPU-aware MPI is unavailable.
//   - Supports paired transfers (`forward_pair`, e.g. psi and V_nl|psi>, or
//     spin-up and spin-down orbitals) and mixed-precision transfers where host
//     FP64 orbitals (`HighT`) are downcast on-the-fly to FP32 (`T`).
// ============================================================================

// Maps C++ scalar and complex types to their corresponding MPI_Datatype.
template <typename T> inline MPI_Datatype get_mpi_type();

template <> inline MPI_Datatype get_mpi_type<double>() { return MPI_DOUBLE; }

template <> inline MPI_Datatype get_mpi_type<float>() { return MPI_FLOAT; }

template <> inline MPI_Datatype get_mpi_type<std::complex<double>>() {
#if defined(MPI_CXX_DOUBLE_COMPLEX)
    return MPI_CXX_DOUBLE_COMPLEX;
#elif defined(MPI_C_DOUBLE_COMPLEX)
    return MPI_C_DOUBLE_COMPLEX;
#else
    static MPI_Datatype complex_type = MPI_DATATYPE_NULL;
    if (complex_type == MPI_DATATYPE_NULL) {
        MPI_Type_contiguous(2, MPI_DOUBLE, &complex_type);
        MPI_Type_commit(&complex_type);
    }
    return complex_type;
#endif
}

template <> inline MPI_Datatype get_mpi_type<std::complex<float>>() {
#if defined(MPI_CXX_FLOAT_COMPLEX)
    return MPI_CXX_FLOAT_COMPLEX;
#elif defined(MPI_C_FLOAT_COMPLEX)
    return MPI_C_FLOAT_COMPLEX;
#else
    static MPI_Datatype complex_float_type = MPI_DATATYPE_NULL;
    if (complex_float_type == MPI_DATATYPE_NULL) {
        MPI_Type_contiguous(2, MPI_FLOAT, &complex_float_type);
        MPI_Type_commit(&complex_float_type);
    }
    return complex_float_type;
#endif
}

// Interior 3D domain bounding box owned by a single MPI rank on the host.
struct SubBox3D {
    int x0 = 0, y0 = 0, z0 = 0; // Interior global start coordinates (0-based,
                                // excluding global ghost layers)
    int nx = 0, ny = 0, nz = 0; // Interior local sub-box dimensions
};

// Ghost-halo padding widths along each axis on the full-grid GPU buffers.
struct Halo3D {
    int hx = 0; // Ghost/boundary layers on each side of X
    int hy = 0; // Ghost/boundary layers on each side of Y
    int hz = 0; // Ghost/boundary layers on each side of Z
};

// ============================================================================
// transpose_3d_cartesian_halo_kernel
// ============================================================================
// Single-array 3D Cartesian scatter/gather kernel (Z-axis unit stride, global
// ghost layers):
//   - to_cartesian == true : Unpacks peer-contiguously received sub-boxes from
//     `src` into full-grid ghost-padded state buffers `dst[b, gx, gy, gz]`.
//   - to_cartesian == false: Packs interior voxels from `src[b, gx, gy, gz]`
//     into peer-ordered contiguous sub-boxes in `dst` for `MPI_Alltoallv`.
// ============================================================================
template <typename T>
HIP_GLOBAL void transpose_3d_cartesian_halo_kernel(
    const T *HIP_RESTRICT src, T *HIP_RESTRICT dst,
    const SubBox3D *HIP_RESTRICT boxes, const size_t *HIP_RESTRICT elem_offsets,
    int n_peers, int b_local, int Gx, int Gy, int Gz, int hx, int hy, int hz,
    bool to_cartesian) {
    int p = static_cast<int>(blockIdx.y);
    int b = static_cast<int>(blockIdx.z);
    if (p >= n_peers || b >= b_local)
        return;

    SubBox3D box = *(boxes + p);
    size_t p_count = static_cast<size_t>(box.nx) * static_cast<size_t>(box.ny) *
                     static_cast<size_t>(box.nz);
    size_t idx =
        static_cast<size_t>(blockIdx.x) * static_cast<size_t>(blockDim.x) +
        static_cast<size_t>(threadIdx.x);
    if (idx >= p_count)
        return;

    int z_loc = static_cast<int>(idx % static_cast<size_t>(box.nz));
    size_t tmp = idx / static_cast<size_t>(box.nz);
    int y_loc = static_cast<int>(tmp % static_cast<size_t>(box.ny));
    int x_loc = static_cast<int>(tmp / static_cast<size_t>(box.ny));

    size_t gx = static_cast<size_t>(box.x0 + x_loc + hx);
    size_t gy = static_cast<size_t>(box.y0 + y_loc + hy);
    size_t gz = static_cast<size_t>(box.z0 + z_loc + hz);

    size_t cart_idx = ((static_cast<size_t>(b) * static_cast<size_t>(Gx) + gx) *
                           static_cast<size_t>(Gy) +
                       gy) *
                          static_cast<size_t>(Gz) +
                      gz;
    size_t pack_idx = (*(elem_offsets + p)) * static_cast<size_t>(b_local) +
                      static_cast<size_t>(b) * p_count + idx;

    if (to_cartesian) {
        *(dst + cart_idx) = *(src + pack_idx);
    } else {
        *(dst + pack_idx) = *(src + cart_idx);
    }
}

// ============================================================================
// gather_3d_cartesian_pair_kernel
// ============================================================================
// Dual-array 3D Cartesian gather kernel (mirror of scatter_3d_cartesian_pair_kernel):
// packs interior voxels from two ghost-padded GPU buffers (`src_a`, `src_b`)
// into peer-interleaved blocks [field_a_peer_block | field_b_peer_block] in
// `dst_pair` for a single reverse `MPI_Alltoallv`.
// ============================================================================
template <typename T>
HIP_GLOBAL void gather_3d_cartesian_pair_kernel(
    const T *HIP_RESTRICT src_a, const T *HIP_RESTRICT src_b,
    T *HIP_RESTRICT dst_pair, const SubBox3D *HIP_RESTRICT boxes,
    const size_t *HIP_RESTRICT elem_offsets, int n_peers, int b_local, int Gx,
    int Gy, int Gz, int hx, int hy, int hz) {
    int p = static_cast<int>(blockIdx.y);
    int b = static_cast<int>(blockIdx.z);
    if (p >= n_peers || b >= b_local)
        return;

    SubBox3D box = *(boxes + p);
    size_t p_count = static_cast<size_t>(box.nx) * static_cast<size_t>(box.ny) *
                     static_cast<size_t>(box.nz);
    size_t idx =
        static_cast<size_t>(blockIdx.x) * static_cast<size_t>(blockDim.x) +
        static_cast<size_t>(threadIdx.x);
    if (idx >= p_count)
        return;

    int z_loc = static_cast<int>(idx % static_cast<size_t>(box.nz));
    size_t tmp = idx / static_cast<size_t>(box.nz);
    int y_loc = static_cast<int>(tmp % static_cast<size_t>(box.ny));
    int x_loc = static_cast<int>(tmp / static_cast<size_t>(box.ny));

    size_t gx = static_cast<size_t>(box.x0 + x_loc + hx);
    size_t gy = static_cast<size_t>(box.y0 + y_loc + hy);
    size_t gz = static_cast<size_t>(box.z0 + z_loc + hz);

    size_t cart_idx = ((static_cast<size_t>(b) * static_cast<size_t>(Gx) + gx) *
                           static_cast<size_t>(Gy) +
                       gy) *
                          static_cast<size_t>(Gz) +
                      gz;

    size_t peer_base = (*(elem_offsets + p)) * static_cast<size_t>(2 * b_local);
    size_t slice_off = static_cast<size_t>(b) * p_count + idx;
    size_t half_peer = static_cast<size_t>(b_local) * p_count;

    *(dst_pair + peer_base + slice_off) = *(src_a + cart_idx);
    *(dst_pair + peer_base + half_peer + slice_off) = *(src_b + cart_idx);
}

// ============================================================================
// scatter_3d_cartesian_pair_kernel
// ============================================================================
// Dual-array 3D Cartesian scatter kernel: unpacks peer-interleaved paired
// blocks [field_a_peer_block | field_b_peer_block] received via a single
// `MPI_Alltoallv` into two independent ghost-padded GPU buffers (`dst_a`,
// `dst_b`).
// ============================================================================
template <typename T>
HIP_GLOBAL void scatter_3d_cartesian_pair_kernel(
    const T *HIP_RESTRICT src_pair, T *HIP_RESTRICT dst_a,
    T *HIP_RESTRICT dst_b, const SubBox3D *HIP_RESTRICT boxes,
    const size_t *HIP_RESTRICT elem_offsets, int n_peers, int b_local, int Gx,
    int Gy, int Gz, int hx, int hy, int hz) {
    int p = static_cast<int>(blockIdx.y);
    int b = static_cast<int>(blockIdx.z);
    if (p >= n_peers || b >= b_local)
        return;

    SubBox3D box = *(boxes + p);
    size_t p_count = static_cast<size_t>(box.nx) * static_cast<size_t>(box.ny) *
                     static_cast<size_t>(box.nz);
    size_t idx =
        static_cast<size_t>(blockIdx.x) * static_cast<size_t>(blockDim.x) +
        static_cast<size_t>(threadIdx.x);
    if (idx >= p_count)
        return;

    int z_loc = static_cast<int>(idx % static_cast<size_t>(box.nz));
    size_t tmp = idx / static_cast<size_t>(box.nz);
    int y_loc = static_cast<int>(tmp % static_cast<size_t>(box.ny));
    int x_loc = static_cast<int>(tmp / static_cast<size_t>(box.ny));

    size_t gx = static_cast<size_t>(box.x0 + x_loc + hx);
    size_t gy = static_cast<size_t>(box.y0 + y_loc + hy);
    size_t gz = static_cast<size_t>(box.z0 + z_loc + hz);

    size_t cart_idx = ((static_cast<size_t>(b) * static_cast<size_t>(Gx) + gx) *
                           static_cast<size_t>(Gy) +
                       gy) *
                          static_cast<size_t>(Gz) +
                      gz;

    size_t peer_base = (*(elem_offsets + p)) * static_cast<size_t>(2 * b_local);
    size_t slice_off = static_cast<size_t>(b) * p_count + idx;
    size_t half_peer = static_cast<size_t>(b_local) * p_count;

    *(dst_a + cart_idx) = *(src_pair + peer_base + slice_off);
    *(dst_b + cart_idx) = *(src_pair + peer_base + half_peer + slice_off);
}
// Elementwise FP64 -> FP32 device conversion kernel (handles both real and
// interleaved complex buffers via scalar reinterpretation).
HIP_GLOBAL void cast_double_to_float_kernel(const double *HIP_RESTRICT src,
                                            float *HIP_RESTRICT dst,
                                            std::size_t n) {
    std::size_t idx =
        static_cast<std::size_t>(blockIdx.x) * static_cast<std::size_t>(blockDim.x) +
        static_cast<std::size_t>(threadIdx.x);
    std::size_t stride =
        static_cast<std::size_t>(gridDim.x) * static_cast<std::size_t>(blockDim.x);
    for (std::size_t i = idx; i < n; i += stride) {
        dst[i] = static_cast<float>(src[i]);
    }
}

// Elementwise FP32 -> FP64 device conversion kernel.
HIP_GLOBAL void cast_float_to_double_kernel(const float *HIP_RESTRICT src,
                                            double *HIP_RESTRICT dst,
                                            std::size_t n) {
    std::size_t idx =
        static_cast<std::size_t>(blockIdx.x) * static_cast<std::size_t>(blockDim.x) +
        static_cast<std::size_t>(threadIdx.x);
    std::size_t stride =
        static_cast<std::size_t>(gridDim.x) * static_cast<std::size_t>(blockDim.x);
    for (std::size_t i = idx; i < n; i += stride) {
        dst[i] = static_cast<double>(src[i]);
    }
}

// Host launcher to downcast `count` elements of `HighT` (double or
// std::complex<double>) into `LowT` (float or std::complex<float>) on `stream`.
template <typename HighT, typename LowT>
inline void launch_cast_high_to_low(const HighT *d_src, LowT *d_dst,
                                    std::size_t count, gpuStream_t stream) {
    static_assert(sizeof(HighT) == 2 * sizeof(LowT),
                  "HighT must be 64-bit and LowT 32-bit");
    if (count == 0) return;
    std::size_t n_scalars = count * (sizeof(HighT) / sizeof(double));
    int blocks = static_cast<int>(std::min<std::size_t>((n_scalars + 255) / 256, 65535));
    cast_double_to_float_kernel<<<blocks, 256, 0, stream>>>(
        reinterpret_cast<const double *>(d_src),
        reinterpret_cast<float *>(d_dst), n_scalars);
}

// Host launcher to upcast `count` elements of `LowT` into `HighT` on `stream`.
template <typename LowT, typename HighT>
inline void launch_cast_low_to_high(const LowT *d_src, HighT *d_dst,
                                    std::size_t count, gpuStream_t stream) {
    static_assert(sizeof(HighT) == 2 * sizeof(LowT),
                  "HighT must be 64-bit and LowT 32-bit");
    if (count == 0) return;
    std::size_t n_scalars = count * (sizeof(HighT) / sizeof(double));
    int blocks = static_cast<int>(std::min<std::size_t>((n_scalars + 255) / 256, 65535));
    cast_float_to_double_kernel<<<blocks, 256, 0, stream>>>(
        reinterpret_cast<const float *>(d_src),
        reinterpret_cast<double *>(d_dst), n_scalars);
}
// ============================================================================
// TransposerStageShare
// ============================================================================
// Staging buffers shared by the transposers of one solver (32 and 64 bit). Only one transposer runs at
// a time (every operation ends with a device synchronize), so they can use the same memory. The buffers
// are sized for the widest element (elem_bytes, the 64-bit wavefunction type) when the first transposer
// is built. A precision switch then never brings new device buffers into GPU-aware MPI: MPICH sees the
// same addresses in 32 and 64 bit steps. Alternating two sets of buffers through MPI_Alltoallv crashed
// large Frontier runs with GPU memory access faults inside MPI.
struct TransposerStageShare {
    size_t elem_bytes = 0;                       // set by the owner: the widest element type
    std::array<void *, 2> d_domain = {{nullptr, nullptr}}, d_band = {{nullptr, nullptr}};
    std::array<void *, 2> h_domain = {{nullptr, nullptr}}, h_band = {{nullptr, nullptr}};
    std::array<size_t, 2> d_domain_bytes = {{0, 0}}, d_band_bytes = {{0, 0}};
    std::array<size_t, 2> h_domain_bytes = {{0, 0}}, h_band_bytes = {{0, 0}};

    // Buffer of at least `bytes` in `slot` (device, or pinned host). Grows only if a later transposer needs
    // more, which cannot happen when elem_bytes covers every user.
    static void *ensure(std::array<void *, 2> &buf, std::array<size_t, 2> &have, size_t slot, size_t bytes, bool host)
    {
        if (have.at(slot) < bytes) {
            if (buf.at(slot) != nullptr) {
                (void)gpuDeviceSynchronize();
                if (host) (void)gpuFreeHost(buf.at(slot)); else (void)gpuFree(buf.at(slot));
            }
            if (host) (void)gpuMallocHost(&buf.at(slot), bytes); else (void)gpuMalloc(&buf.at(slot), bytes);
            have.at(slot) = bytes;
        }
        return buf.at(slot);
    }
    ~TransposerStageShare()
    {
        (void)gpuDeviceSynchronize();
        for (size_t i = 0; i < 2; ++i) {
            if (d_domain.at(i)) (void)gpuFree(d_domain.at(i));
            if (d_band.at(i)) (void)gpuFree(d_band.at(i));
            if (h_domain.at(i)) (void)gpuFreeHost(h_domain.at(i));
            if (h_band.at(i)) (void)gpuFreeHost(h_band.at(i));
        }
    }
};

// ============================================================================
// CartesianWavefunctionTransposer<T>
// ============================================================================
// Orchestrates parallel all-to-all transpositions between RMGDFT's 3D domain-
// decomposed host orbital blocks and state-decomposed full-grid GPU buffers
// for the GPU RMM-DIIS multigrid eigensolver and preconditioner.
// ============================================================================
template <typename T> class CartesianWavefunctionTransposer {
  public:
    // Gathers all peers' 3D sub-box coordinates, partitions `total_states` into
    // uniform `b_local_ * n_ranks_` batches plus any remainder states, builds
    // MPI_Alltoallv displacement tables, and allocates staging buffers/streams.
    CartesianWavefunctionTransposer(MPI_Comm parent_comm, int total_states,
                                    int Nx, int Ny, int Nz, SubBox3D my_box,
                                    Halo3D gpu_global_halo = Halo3D{0, 0, 0},
                                    int desired_batch_states = 1024,
                                    bool enable_pair_buffers = true,
#if GPU_AWARE_MPI
                                    bool gpu_aware_mpi = true,
#else
                                    bool gpu_aware_mpi = false,
#endif
                                    std::shared_ptr<TransposerStageShare> stage_share = nullptr)
        : total_states_(total_states), Nx_(Nx), Ny_(Ny), Nz_(Nz),
          my_box_(my_box), halo_(gpu_global_halo),
          pair_enabled_(enable_pair_buffers), gpu_aware_mpi_(gpu_aware_mpi),
          stage_share_(stage_share) {
        MPI_Comm_dup(parent_comm, &comm_);
        MPI_Comm_size(comm_, &n_ranks_);
        MPI_Comm_rank(comm_, &rank_);
        assert(total_states_ > 0);
        assert(desired_batch_states > 0);

        // Partition total_states into uniform waves (each rank receives
        // b_local_ full-grid states per wave) plus any remainder wave.
        if (n_ranks_ <= desired_batch_states && n_ranks_ <= total_states_) {
            b_local_ = std::max(1, desired_batch_states / n_ranks_);
            batch_states_ = b_local_ * n_ranks_;
            n_uniform_batches_ = total_states_ / batch_states_;
            rem_states_ = total_states_ % batch_states_;
        } else {
            b_local_ = 0;
            batch_states_ = total_states_;
            n_uniform_batches_ = 0;
            rem_states_ = total_states_;
        }

        my_g_local_ = static_cast<size_t>(my_box_.nx) *
                      static_cast<size_t>(my_box_.ny) *
                      static_cast<size_t>(my_box_.nz);
        interior_grid_ = static_cast<size_t>(Nx_) * static_cast<size_t>(Ny_) *
                         static_cast<size_t>(Nz_);

        Gx_ = Nx_ + 2 * halo_.hx;
        Gy_ = Ny_ + 2 * halo_.hy;
        Gz_ = Nz_ + 2 * halo_.hz;
        gpu_allocated_grid_ = static_cast<size_t>(Gx_) *
                              static_cast<size_t>(Gy_) *
                              static_cast<size_t>(Gz_);

        // Gather every rank's 3D Cartesian sub-box metadata and compute prefix
        // voxel offsets into the global interior grid.
        boxes_.resize(static_cast<size_t>(n_ranks_));
        MPI_Allgather(&my_box_, static_cast<int>(sizeof(SubBox3D)), MPI_BYTE,
                      boxes_.data(), static_cast<int>(sizeof(SubBox3D)),
                      MPI_BYTE, comm_);

        elem_offsets_.resize(static_cast<size_t>(n_ranks_ + 1), 0);
        max_g_local_ = 0;
        for (int p = 0; p < n_ranks_; ++p) {
            size_t up = static_cast<size_t>(p);
            size_t cnt = static_cast<size_t>(boxes_.at(up).nx) *
                         static_cast<size_t>(boxes_.at(up).ny) *
                         static_cast<size_t>(boxes_.at(up).nz);
            elem_offsets_.at(up + 1) = elem_offsets_.at(up) + cnt;
            max_g_local_ = std::max(max_g_local_, cnt);
        }
        assert(elem_offsets_.at(static_cast<size_t>(n_ranks_)) ==
               interior_grid_);

        (void)gpuMalloc(&d_boxes_,
                        static_cast<size_t>(n_ranks_) * sizeof(SubBox3D));
        (void)gpuMemcpy(d_boxes_, boxes_.data(),
                        static_cast<size_t>(n_ranks_) * sizeof(SubBox3D),
                        gpuMemcpyHostToDevice);

        (void)gpuMalloc(&d_elem_offsets_,
                        static_cast<size_t>(n_ranks_ + 1) * sizeof(size_t));
        (void)gpuMemcpy(d_elem_offsets_, elem_offsets_.data(),
                        static_cast<size_t>(n_ranks_ + 1) * sizeof(size_t),
                        gpuMemcpyHostToDevice);

        build_alltoallv_tables();

        // Allocate 1 or 2 double-buffered staging slots (device-only when
        // gpu_aware_mpi_ is enabled, or pinned host + device when host-staged).
        size_t max_stage_states_domain = static_cast<size_t>(
            std::max(n_uniform_batches_ > 0 ? batch_states_ : 0, rem_states_));
        int max_b_local_band = std::max(b_local_, my_rem_local_);
        size_t mult = pair_enabled_ ? 2 : 1;

        // With a shared stage, size for the widest element of its users so every transposer fits.
        size_t stage_elem = sizeof(T);
        if (stage_share_) stage_elem = std::max(stage_elem, stage_share_->elem_bytes);
        size_t domain_stage_bytes = std::max<size_t>(
            1, mult * max_stage_states_domain * my_g_local_ * stage_elem);
        size_t band_stage_bytes =
            std::max<size_t>(1, mult * static_cast<size_t>(max_b_local_band) *
                                    interior_grid_ * stage_elem);

        size_t num_slots = (n_uniform_batches_ > 1) ? 2 : 1;
        for (size_t i = 0; i < 2; ++i) {
            if (i < num_slots && stage_share_) {
                auto &sh = *stage_share_;
                if (gpu_aware_mpi_) {
                    d_domain_stage_.at(i) = static_cast<T *>(TransposerStageShare::ensure(sh.d_domain, sh.d_domain_bytes, i, domain_stage_bytes, false));
                } else {
                    h_domain_stage_.at(i) = static_cast<T *>(TransposerStageShare::ensure(sh.h_domain, sh.h_domain_bytes, i, domain_stage_bytes, true));
                    h_band_stage_.at(i) = static_cast<T *>(TransposerStageShare::ensure(sh.h_band, sh.h_band_bytes, i, band_stage_bytes, true));
                }
                d_band_stage_.at(i) = static_cast<T *>(TransposerStageShare::ensure(sh.d_band, sh.d_band_bytes, i, band_stage_bytes, false));
            } else if (i < num_slots) {
                if (gpu_aware_mpi_) {
                    (void)gpuMalloc(&d_domain_stage_.at(i), domain_stage_bytes);
                } else {
                    (void)gpuMallocHost(reinterpret_cast<void **>(&h_domain_stage_.at(i)), domain_stage_bytes);
                    (void)gpuMallocHost(reinterpret_cast<void **>(&h_band_stage_.at(i)), band_stage_bytes);
                }
                (void)gpuMalloc(&d_band_stage_.at(i), band_stage_bytes);
            }
            (void)gpuStreamCreate(&copy_stream_.at(i));
            (void)gpuStreamCreate(&work_stream_.at(i));
        }
    }

    // Frees device/pinned staging buffers, streams, and the duplicated MPI_Comm.
    ~CartesianWavefunctionTransposer() {
        (void)gpuDeviceSynchronize();
        (void)gpuFree(d_boxes_);
        (void)gpuFree(d_elem_offsets_);
        for (size_t i = 0; i < 2; ++i) {
            if (!stage_share_) {                 // shared staging is freed by its owner
                if (d_domain_stage_.at(i) != nullptr)
                    (void)gpuFree(d_domain_stage_.at(i));
                if (d_band_stage_.at(i) != nullptr)
                    (void)gpuFree(d_band_stage_.at(i));
                if (h_domain_stage_.at(i) != nullptr)
                    (void)gpuFreeHost(h_domain_stage_.at(i));
                if (h_band_stage_.at(i) != nullptr)
                    (void)gpuFreeHost(h_band_stage_.at(i));
            }
            if (d_high_stage_.at(i) != nullptr)
                (void)gpuFree(d_high_stage_.at(i));
            (void)gpuStreamDestroy(copy_stream_.at(i));
            (void)gpuStreamDestroy(work_stream_.at(i));
        }
        int finalized = 0;
        MPI_Finalized(&finalized);
        if (!finalized && comm_ != MPI_COMM_NULL) {
            MPI_Comm_free(&comm_);
        }
    }
    CartesianWavefunctionTransposer(const CartesianWavefunctionTransposer &) =
        delete;
    CartesianWavefunctionTransposer &
    operator=(const CartesianWavefunctionTransposer &) = delete;
    // ============================================================================
    // forward_pair (Same-Precision T -> T)
    // ============================================================================
    // Transposes a pair of domain-decomposed host arrays (`h_pinned_a`,
    // `h_pinned_b`, e.g. psi and V_nl|psi> or spin-up and spin-down orbitals)
    // into two separate ghost-padded full-grid GPU buffers (`d_gpu_band_a`,
    // `d_gpu_band_b`) using a single interleaved MPI_Alltoallv per batch wave.
    // ============================================================================
    void forward_pair(const T *h_pinned_a, const T *h_pinned_b, T *d_gpu_band_a,
                      T *d_gpu_band_b) {
        if (!gpu_aware_mpi_) {
            forward_pair_host_staged(h_pinned_a, h_pinned_b, d_gpu_band_a,
                                     d_gpu_band_b);
            return;
        }
        assert(pair_enabled_);
        size_t domain_batch_elems =
            static_cast<size_t>(batch_states_) * my_g_local_;
        if (n_uniform_batches_ > 0 && domain_batch_elems > 0) {
            stage_pair_h2d(h_pinned_a, h_pinned_b, d_domain_stage_.at(0),
                           b_local_, copy_stream_.at(0));
        }
        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            size_t nxt = static_cast<size_t>((step + 1) % 2);
            (void)gpuStreamSynchronize(copy_stream_.at(cur));
            if (step + 1 < n_uniform_batches_ && domain_batch_elems > 0) {
                (void)gpuStreamSynchronize(work_stream_.at(nxt));
                size_t next_off =
                    static_cast<size_t>(step + 1) * domain_batch_elems;
                stage_pair_h2d(h_pinned_a + next_off, h_pinned_b + next_off,
                               d_domain_stage_.at(nxt), b_local_,
                               copy_stream_.at(nxt));
            }
            MPI_Alltoallv(d_domain_stage_.at(cur), u2_sendcounts_.data(),
                          u2_sdispls_.data(), get_mpi_type<T>(),
                          d_band_stage_.at(cur), u2_recvcounts_.data(),
                          u2_rdispls_.data(), get_mpi_type<T>(), comm_);
            size_t band_off =
                static_cast<size_t>(step * b_local_) * gpu_allocated_grid_;
            launch_3d_scatter_pair(
                d_band_stage_.at(cur), d_gpu_band_a + band_off,
                d_gpu_band_b + band_off, b_local_, work_stream_.at(cur));
        }
        (void)gpuDeviceSynchronize();
        if (rem_states_ > 0) {
            forward_pair_remainder(h_pinned_a, h_pinned_b, d_gpu_band_a,
                                   d_gpu_band_b);
            (void)gpuDeviceSynchronize();
        }
    }

    // ============================================================================
    // forward (Same-Precision T -> T)
    // ============================================================================
    // Transposes a single domain-decomposed host orbital block (`h_pinned_domain`)
    // into a state-decomposed ghost-padded full-grid GPU buffer
    // (`d_gpu_cartesian_band`) using 2-slot double-buffered H2D staging and
    // GPU-aware MPI_Alltoallv.
    // ============================================================================
    void forward(const T *h_pinned_domain, T *d_gpu_cartesian_band) {
        if (!gpu_aware_mpi_) {
            forward_host_staged(h_pinned_domain, d_gpu_cartesian_band);
            return;
        }
        size_t domain_batch_elems =
            static_cast<size_t>(batch_states_) * my_g_local_;
        if (n_uniform_batches_ > 0 && domain_batch_elems > 0) {
            (void)gpuMemcpyAsync(d_domain_stage_.at(0), h_pinned_domain,
                                 domain_batch_elems * sizeof(T),
                                 gpuMemcpyHostToDevice, copy_stream_.at(0));
        }
        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            size_t nxt = static_cast<size_t>((step + 1) % 2);
            (void)gpuStreamSynchronize(copy_stream_.at(cur));
            if (step + 1 < n_uniform_batches_ && domain_batch_elems > 0) {
                (void)gpuStreamSynchronize(work_stream_.at(nxt));
                const T *h_nxt =
                    h_pinned_domain +
                    static_cast<size_t>(step + 1) * domain_batch_elems;
                (void)gpuMemcpyAsync(d_domain_stage_.at(nxt), h_nxt,
                                     domain_batch_elems * sizeof(T),
                                     gpuMemcpyHostToDevice,
                                     copy_stream_.at(nxt));
            }
            MPI_Alltoallv(d_domain_stage_.at(cur), u_sendcounts_.data(),
                          u_sdispls_.data(), get_mpi_type<T>(),
                          d_band_stage_.at(cur), u_recvcounts_.data(),
                          u_rdispls_.data(), get_mpi_type<T>(), comm_);
            T *d_dst =
                d_gpu_cartesian_band +
                static_cast<size_t>(step * b_local_) * gpu_allocated_grid_;
            launch_3d_transpose(d_band_stage_.at(cur), d_dst, b_local_, true,
                                work_stream_.at(cur));
        }
        (void)gpuDeviceSynchronize();
        if (rem_states_ > 0) {
            forward_remainder(h_pinned_domain, d_gpu_cartesian_band);
            (void)gpuDeviceSynchronize();
        }
    }

    // ============================================================================
    // forward<HighT> (Mixed-Precision HighT -> T)
    // ============================================================================
    // Uploads FP64 host orbitals (`HighT`) to a device staging buffer, downcasts
    // them to FP32 (`T`) on the GPU before MPI_Alltoallv to halve MPI wire
    // bandwidth, and scatters into `d_gpu_cartesian_band`.
    // ============================================================================
    template <typename HighT>
    void forward(const HighT *h_pinned_domain, T *d_gpu_cartesian_band) {
        if constexpr (std::is_same_v<HighT, T>) {
            forward(static_cast<const T *>(h_pinned_domain), d_gpu_cartesian_band);
            return;
        }
        if (!gpu_aware_mpi_) {
            forward_host_staged(h_pinned_domain, d_gpu_cartesian_band);
            return;
        }
        HighT *d_hi[2] = {ensure_high_stage<HighT>(0), ensure_high_stage<HighT>(1)};
        size_t domain_batch_elems = static_cast<size_t>(batch_states_) * my_g_local_;
        if (n_uniform_batches_ > 0 && domain_batch_elems > 0) {
            (void)gpuMemcpyAsync(d_hi[0], h_pinned_domain, domain_batch_elems * sizeof(HighT), gpuMemcpyHostToDevice, copy_stream_.at(0));
            launch_cast_high_to_low(d_hi[0], d_domain_stage_.at(0), domain_batch_elems, copy_stream_.at(0));
        }
        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            size_t nxt = static_cast<size_t>((step + 1) % 2);
            (void)gpuStreamSynchronize(copy_stream_.at(cur));
            if (step + 1 < n_uniform_batches_ && domain_batch_elems > 0) {
                (void)gpuStreamSynchronize(work_stream_.at(nxt));
                const HighT *h_nxt = h_pinned_domain + static_cast<size_t>(step + 1) * domain_batch_elems;
                (void)gpuMemcpyAsync(d_hi[nxt], h_nxt, domain_batch_elems * sizeof(HighT), gpuMemcpyHostToDevice, copy_stream_.at(nxt));
                launch_cast_high_to_low(d_hi[nxt], d_domain_stage_.at(nxt), domain_batch_elems, copy_stream_.at(nxt));
            }
            MPI_Alltoallv(d_domain_stage_.at(cur), u_sendcounts_.data(), u_sdispls_.data(), get_mpi_type<T>(),
                          d_band_stage_.at(cur), u_recvcounts_.data(), u_rdispls_.data(), get_mpi_type<T>(), comm_);
            T *d_dst = d_gpu_cartesian_band + static_cast<size_t>(step * b_local_) * gpu_allocated_grid_;
            launch_3d_transpose(d_band_stage_.at(cur), d_dst, b_local_, true, work_stream_.at(cur));
        }
        (void)gpuDeviceSynchronize();
        if (rem_states_ > 0) {
            size_t offset_elems = static_cast<size_t>(n_uniform_batches_ * batch_states_) * my_g_local_;
            size_t rem_elems = static_cast<size_t>(rem_states_) * my_g_local_;
            size_t band_offset = static_cast<size_t>(n_uniform_batches_ * b_local_) * gpu_allocated_grid_;
            if (rem_elems > 0) {
                (void)gpuMemcpyAsync(d_hi[0], h_pinned_domain + offset_elems, rem_elems * sizeof(HighT), gpuMemcpyHostToDevice, copy_stream_.at(0));
                launch_cast_high_to_low(d_hi[0], d_domain_stage_.at(0), rem_elems, copy_stream_.at(0));
                (void)gpuStreamSynchronize(copy_stream_.at(0));
            }
            MPI_Alltoallv(d_domain_stage_.at(0), r_sendcounts_.data(), r_sdispls_.data(), get_mpi_type<T>(),
                          d_band_stage_.at(0), r_recvcounts_.data(), r_rdispls_.data(), get_mpi_type<T>(), comm_);
            if (my_rem_local_ > 0) {
                launch_3d_transpose(d_band_stage_.at(0), d_gpu_cartesian_band + band_offset, my_rem_local_, true, work_stream_.at(0));
            }
            (void)gpuDeviceSynchronize();
        }
    }
    // ============================================================================
    // inverse (Same-Precision T -> T)
    // ============================================================================
    // Gathers interior grid voxels from state-decomposed GPU buffers
    // (`d_gpu_cartesian_band`), executes the reverse MPI_Alltoallv across ranks,
    // and copies the updated domain-decomposed orbitals back to host
    // (`h_pinned_domain`).
    // ============================================================================
    void inverse(const T *d_gpu_cartesian_band, T *h_pinned_domain) {
        if (!gpu_aware_mpi_) {
            inverse_host_staged(d_gpu_cartesian_band, h_pinned_domain);
            return;
        }
        size_t domain_batch_elems =
            static_cast<size_t>(batch_states_) * my_g_local_;
        if (n_uniform_batches_ > 0) {
            launch_3d_transpose(d_gpu_cartesian_band, d_band_stage_.at(0),
                                b_local_, false, work_stream_.at(0));
        }
        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            size_t nxt = static_cast<size_t>((step + 1) % 2);
            (void)gpuStreamSynchronize(work_stream_.at(cur));
            if (step + 1 < n_uniform_batches_) {
                (void)gpuStreamSynchronize(copy_stream_.at(nxt));
                const T *d_nxt = d_gpu_cartesian_band +
                                 static_cast<size_t>((step + 1) * b_local_) *
                                     gpu_allocated_grid_;
                launch_3d_transpose(d_nxt, d_band_stage_.at(nxt), b_local_,
                                    false, work_stream_.at(nxt));
            }
            MPI_Alltoallv(d_band_stage_.at(cur), u_recvcounts_.data(),
                          u_rdispls_.data(), get_mpi_type<T>(),
                          d_domain_stage_.at(cur), u_sendcounts_.data(),
                          u_sdispls_.data(), get_mpi_type<T>(), comm_);
            if (domain_batch_elems > 0) {
                T *h_dst = h_pinned_domain +
                           static_cast<size_t>(step) * domain_batch_elems;
                (void)gpuMemcpyAsync(h_dst, d_domain_stage_.at(cur),
                                     domain_batch_elems * sizeof(T),
                                     gpuMemcpyDeviceToHost,
                                     copy_stream_.at(cur));
            }
        }
        (void)gpuDeviceSynchronize();
        if (rem_states_ > 0) {
            inverse_remainder(d_gpu_cartesian_band, h_pinned_domain);
            (void)gpuDeviceSynchronize();
        }
    }

    // ============================================================================
    // forward_pair<HighT> (Mixed-Precision HighT -> T)
    // ============================================================================
    // Uploads paired FP64 host arrays (`h_pinned_a`, `h_pinned_b`), downcasts
    // them on device to FP32 (`T`), exchanges them in a single interleaved
    // MPI_Alltoallv, and unpacks them into `d_gpu_band_a` and `d_gpu_band_b`.
    // ============================================================================
    template <typename HighT>
    void forward_pair(const HighT *h_pinned_a, const HighT *h_pinned_b,
                      T *d_gpu_band_a, T *d_gpu_band_b) {
        if constexpr (std::is_same_v<HighT, T>) {
            forward_pair(static_cast<const T *>(h_pinned_a),
                         static_cast<const T *>(h_pinned_b), d_gpu_band_a, d_gpu_band_b);
            return;
        }
        if (!gpu_aware_mpi_) {
            forward_pair_host_staged(h_pinned_a, h_pinned_b, d_gpu_band_a, d_gpu_band_b);
            return;
        }
        assert(pair_enabled_);
        HighT *d_hi[2] = {ensure_high_stage<HighT>(0), ensure_high_stage<HighT>(1)};
        size_t domain_batch_elems = static_cast<size_t>(batch_states_) * my_g_local_;
        if (n_uniform_batches_ > 0 && domain_batch_elems > 0) {
            stage_pair_h2d_high(h_pinned_a, h_pinned_b, d_hi[0], b_local_, copy_stream_.at(0));
            launch_cast_high_to_low(d_hi[0], d_domain_stage_.at(0), 2 * domain_batch_elems, copy_stream_.at(0));
        }
        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            size_t nxt = static_cast<size_t>((step + 1) % 2);
            (void)gpuStreamSynchronize(copy_stream_.at(cur));
            if (step + 1 < n_uniform_batches_ && domain_batch_elems > 0) {
                (void)gpuStreamSynchronize(work_stream_.at(nxt));
                size_t next_off = static_cast<size_t>(step + 1) * domain_batch_elems;
                stage_pair_h2d_high(h_pinned_a + next_off, h_pinned_b + next_off, d_hi[nxt], b_local_, copy_stream_.at(nxt));
                launch_cast_high_to_low(d_hi[nxt], d_domain_stage_.at(nxt), 2 * domain_batch_elems, copy_stream_.at(nxt));
            }
            MPI_Alltoallv(d_domain_stage_.at(cur), u2_sendcounts_.data(), u2_sdispls_.data(), get_mpi_type<T>(),
                          d_band_stage_.at(cur), u2_recvcounts_.data(), u2_rdispls_.data(), get_mpi_type<T>(), comm_);
            size_t band_off = static_cast<size_t>(step * b_local_) * gpu_allocated_grid_;
            launch_3d_scatter_pair(d_band_stage_.at(cur), d_gpu_band_a + band_off, d_gpu_band_b + band_off, b_local_, work_stream_.at(cur));
        }
        (void)gpuDeviceSynchronize();
        if (rem_states_ > 0) {
            size_t offset_elems = static_cast<size_t>(n_uniform_batches_ * batch_states_) * my_g_local_;
            size_t band_offset = static_cast<size_t>(n_uniform_batches_ * b_local_) * gpu_allocated_grid_;
            for (size_t p = 0; p < static_cast<size_t>(n_ranks_); ++p) {
                size_t h_off = offset_elems + static_cast<size_t>(r_sdispls_.at(p));
                size_t d_off = static_cast<size_t>(r2_sdispls_.at(p));
                size_t cnt = static_cast<size_t>(r_sendcounts_.at(p));
                if (cnt > 0) {
                    (void)gpuMemcpyAsync(d_hi[0] + d_off, h_pinned_a + h_off, cnt * sizeof(HighT), gpuMemcpyHostToDevice, copy_stream_.at(0));
                    (void)gpuMemcpyAsync(d_hi[0] + d_off + cnt, h_pinned_b + h_off, cnt * sizeof(HighT), gpuMemcpyHostToDevice, copy_stream_.at(0));
                    launch_cast_high_to_low(d_hi[0] + d_off, d_domain_stage_.at(0) + d_off, 2 * cnt, copy_stream_.at(0));
                }
            }
            (void)gpuStreamSynchronize(copy_stream_.at(0));
            MPI_Alltoallv(d_domain_stage_.at(0), r2_sendcounts_.data(), r2_sdispls_.data(), get_mpi_type<T>(),
                          d_band_stage_.at(0), r2_recvcounts_.data(), r2_rdispls_.data(), get_mpi_type<T>(), comm_);
            if (my_rem_local_ > 0) {
                launch_3d_scatter_pair(d_band_stage_.at(0), d_gpu_band_a + band_offset, d_gpu_band_b + band_offset, my_rem_local_, work_stream_.at(0));
            }
            (void)gpuDeviceSynchronize();
        }
    }
    // ============================================================================
    // inverse<HighT> (Mixed-Precision T -> HighT)
    // ============================================================================
    // Gathers FP32 (`T`) orbitals from `d_gpu_cartesian_band`, runs the reverse
    // MPI_Alltoallv in FP32, upcasts to canonical FP64 (`HighT`) on device, and
    // downloads the result into `h_pinned_domain`.
    // ============================================================================
    template <typename HighT>
    void inverse(const T *d_gpu_cartesian_band, HighT *h_pinned_domain) {
        if constexpr (std::is_same_v<HighT, T>) {
            inverse(d_gpu_cartesian_band, static_cast<T *>(h_pinned_domain));
            return;
        }
        if (!gpu_aware_mpi_) {
            inverse_host_staged(d_gpu_cartesian_band, h_pinned_domain);
            return;
        }
        HighT *d_hi[2] = {ensure_high_stage<HighT>(0), ensure_high_stage<HighT>(1)};
        size_t domain_batch_elems = static_cast<size_t>(batch_states_) * my_g_local_;
        if (n_uniform_batches_ > 0) {
            launch_3d_transpose(d_gpu_cartesian_band, d_band_stage_.at(0), b_local_, false, work_stream_.at(0));
        }
        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            size_t nxt = static_cast<size_t>((step + 1) % 2);
            (void)gpuStreamSynchronize(work_stream_.at(cur));
            if (step + 1 < n_uniform_batches_) {
                (void)gpuStreamSynchronize(copy_stream_.at(nxt));
                const T *d_nxt = d_gpu_cartesian_band + static_cast<size_t>((step + 1) * b_local_) * gpu_allocated_grid_;
                launch_3d_transpose(d_nxt, d_band_stage_.at(nxt), b_local_, false, work_stream_.at(nxt));
            }
            MPI_Alltoallv(d_band_stage_.at(cur), u_recvcounts_.data(), u_rdispls_.data(), get_mpi_type<T>(),
                          d_domain_stage_.at(cur), u_sendcounts_.data(), u_sdispls_.data(), get_mpi_type<T>(), comm_);
            if (domain_batch_elems > 0) {
                launch_cast_low_to_high(d_domain_stage_.at(cur), d_hi[cur], domain_batch_elems, copy_stream_.at(cur));
                HighT *h_dst = h_pinned_domain + static_cast<size_t>(step) * domain_batch_elems;
                (void)gpuMemcpyAsync(h_dst, d_hi[cur], domain_batch_elems * sizeof(HighT), gpuMemcpyDeviceToHost, copy_stream_.at(cur));
            }
        }
        (void)gpuDeviceSynchronize();
        if (rem_states_ > 0) {
            size_t offset_elems = static_cast<size_t>(n_uniform_batches_ * batch_states_) * my_g_local_;
            size_t rem_elems = static_cast<size_t>(rem_states_) * my_g_local_;
            size_t band_offset = static_cast<size_t>(n_uniform_batches_ * b_local_) * gpu_allocated_grid_;
            if (my_rem_local_ > 0) {
                launch_3d_transpose(d_gpu_cartesian_band + band_offset, d_band_stage_.at(0), my_rem_local_, false, work_stream_.at(0));
                (void)gpuStreamSynchronize(work_stream_.at(0));
            }
            MPI_Alltoallv(d_band_stage_.at(0), r_recvcounts_.data(), r_rdispls_.data(), get_mpi_type<T>(),
                          d_domain_stage_.at(0), r_sendcounts_.data(), r_sdispls_.data(), get_mpi_type<T>(), comm_);
            if (rem_elems > 0) {
                launch_cast_low_to_high(d_domain_stage_.at(0), d_hi[0], rem_elems, copy_stream_.at(0));
                (void)gpuMemcpyAsync(h_pinned_domain + offset_elems, d_hi[0], rem_elems * sizeof(HighT), gpuMemcpyDeviceToHost, copy_stream_.at(0));
            }
            (void)gpuDeviceSynchronize();
        }
    }

    // Returns the number of full-grid states assigned to this MPI rank.
    int my_band_states() const {
        return (total_states_ / n_ranks_) +
               (rank_ < (total_states_ % n_ranks_) ? 1 : 0);
    }

    // Returns the total element count (including ghost layers) of this rank's
    // state-decomposed GPU orbital buffer.
    size_t gpu_band_buffer_elements() const {
        return static_cast<size_t>(my_band_states()) * gpu_allocated_grid_;
    }

    // Accessors for ghost-padded global grid dimensions.
    int Gx() const { return Gx_; }
    int Gy() const { return Gy_; }
    int Gz() const { return Gz_; }

    // ============================================================================
    // inverse_pair (Same-Precision T -> T)
    // ============================================================================
    void inverse_pair(const T *d_gpu_band_a, const T *d_gpu_band_b,
                      T *h_pinned_a, T *h_pinned_b) {
        if (!gpu_aware_mpi_) {
            inverse_pair_host_staged(d_gpu_band_a, d_gpu_band_b, h_pinned_a,
                                     h_pinned_b);
            return;
        }
        assert(pair_enabled_);
        size_t domain_batch_elems =
            static_cast<size_t>(batch_states_) * my_g_local_;
        if (n_uniform_batches_ > 0) {
            launch_3d_gather_pair(d_gpu_band_a, d_gpu_band_b,
                                  d_band_stage_.at(0), b_local_,
                                  work_stream_.at(0));
        }
        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            size_t nxt = static_cast<size_t>((step + 1) % 2);
            (void)gpuStreamSynchronize(work_stream_.at(cur));
            if (step + 1 < n_uniform_batches_) {
                (void)gpuStreamSynchronize(copy_stream_.at(nxt));
                size_t nxt_off =
                    static_cast<size_t>((step + 1) * b_local_) * gpu_allocated_grid_;
                launch_3d_gather_pair(d_gpu_band_a + nxt_off,
                                      d_gpu_band_b + nxt_off,
                                      d_band_stage_.at(nxt), b_local_,
                                      work_stream_.at(nxt));
            }
            MPI_Alltoallv(d_band_stage_.at(cur), u2_recvcounts_.data(),
                          u2_rdispls_.data(), get_mpi_type<T>(),
                          d_domain_stage_.at(cur), u2_sendcounts_.data(),
                          u2_sdispls_.data(), get_mpi_type<T>(), comm_);
            if (domain_batch_elems > 0) {
                size_t dst_off =
                    static_cast<size_t>(step) * domain_batch_elems;
                unstage_pair_d2h(d_domain_stage_.at(cur), h_pinned_a + dst_off,
                                 h_pinned_b + dst_off, b_local_,
                                 copy_stream_.at(cur));
            }
        }
        (void)gpuDeviceSynchronize();
        if (rem_states_ > 0) {
            inverse_pair_remainder(d_gpu_band_a, d_gpu_band_b, h_pinned_a,
                                   h_pinned_b);
            (void)gpuDeviceSynchronize();
        }
    }

  private:
    // ============================================================================
    // Host-Staged Mixed-Precision Fallbacks (`gpu_aware_mpi_ == false`)
    // Used when MPI cannot directly access device pointers: casts FP64 host
    // orbitals to FP32 into pinned staging memory, runs host MPI_Alltoallv,
    // uploads to device, and scatters into the ghost-padded GPU band buffers.
    // ============================================================================

    template <typename HighT>
    void forward_host_staged(const HighT *h_pinned_domain, T *d_gpu_cartesian_band) {
        size_t domain_batch_elems =
            static_cast<size_t>(batch_states_) * my_g_local_;
        size_t band_batch_elems =
            static_cast<size_t>(b_local_) * interior_grid_;

        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            (void)gpuStreamSynchronize(copy_stream_.at(cur));

            const HighT *h_src =
                h_pinned_domain + static_cast<size_t>(step) * domain_batch_elems;
            for (size_t i = 0; i < domain_batch_elems; ++i) {
                h_domain_stage_.at(cur)[i] = static_cast<T>(h_src[i]);
            }

            MPI_Alltoallv(h_domain_stage_.at(cur), u_sendcounts_.data(),
                          u_sdispls_.data(), get_mpi_type<T>(),
                          h_band_stage_.at(cur), u_recvcounts_.data(),
                          u_rdispls_.data(), get_mpi_type<T>(), comm_);

            if (band_batch_elems > 0) {
                (void)gpuMemcpyAsync(d_band_stage_.at(cur), h_band_stage_.at(cur),
                                     band_batch_elems * sizeof(T),
                                     gpuMemcpyHostToDevice, copy_stream_.at(cur));
                (void)gpuStreamSynchronize(copy_stream_.at(cur));
                T *d_dst = d_gpu_cartesian_band +
                           static_cast<size_t>(step * b_local_) *
                               gpu_allocated_grid_;
                launch_3d_transpose(d_band_stage_.at(cur), d_dst, b_local_, true,
                                    work_stream_.at(cur));
            }
        }
        (void)gpuDeviceSynchronize();

        if (rem_states_ > 0) {
            size_t offset_elems =
                static_cast<size_t>(n_uniform_batches_ * batch_states_) *
                my_g_local_;
            size_t rem_elems = static_cast<size_t>(rem_states_) * my_g_local_;
            size_t band_offset =
                static_cast<size_t>(n_uniform_batches_ * b_local_) *
                gpu_allocated_grid_;
            size_t rem_band_elems =
                static_cast<size_t>(my_rem_local_) * interior_grid_;

            const HighT *h_src = h_pinned_domain + offset_elems;
            for (size_t i = 0; i < rem_elems; ++i) {
                h_domain_stage_.at(0)[i] = static_cast<T>(h_src[i]);
            }

            MPI_Alltoallv(h_domain_stage_.at(0), r_sendcounts_.data(),
                          r_sdispls_.data(), get_mpi_type<T>(),
                          h_band_stage_.at(0), r_recvcounts_.data(),
                          r_rdispls_.data(), get_mpi_type<T>(), comm_);

            if (rem_band_elems > 0) {
                (void)gpuMemcpyAsync(d_band_stage_.at(0), h_band_stage_.at(0),
                                     rem_band_elems * sizeof(T),
                                     gpuMemcpyHostToDevice, copy_stream_.at(0));
                (void)gpuStreamSynchronize(copy_stream_.at(0));
                launch_3d_transpose(d_band_stage_.at(0),
                                    d_gpu_cartesian_band + band_offset,
                                    my_rem_local_, true, work_stream_.at(0));
            }
            (void)gpuDeviceSynchronize();
        }
    }

    template <typename HighT>
    void forward_pair_host_staged(const HighT *h_pinned_a, const HighT *h_pinned_b,
                                  T *d_gpu_band_a, T *d_gpu_band_b) {
        assert(pair_enabled_);
        size_t domain_batch_elems =
            static_cast<size_t>(batch_states_) * my_g_local_;
        size_t band_pair_elems =
            2 * static_cast<size_t>(b_local_) * interior_grid_;

        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            (void)gpuStreamSynchronize(work_stream_.at(cur));

            size_t off = static_cast<size_t>(step) * domain_batch_elems;
            pack_pair_host_cast(h_pinned_a + off, h_pinned_b + off,
                                h_domain_stage_.at(cur), b_local_);

            MPI_Alltoallv(h_domain_stage_.at(cur), u2_sendcounts_.data(),
                          u2_sdispls_.data(), get_mpi_type<T>(),
                          h_band_stage_.at(cur), u2_recvcounts_.data(),
                          u2_rdispls_.data(), get_mpi_type<T>(), comm_);

            if (band_pair_elems > 0) {
                (void)gpuMemcpyAsync(d_band_stage_.at(cur), h_band_stage_.at(cur),
                                     band_pair_elems * sizeof(T),
                                     gpuMemcpyHostToDevice, copy_stream_.at(cur));
                (void)gpuStreamSynchronize(copy_stream_.at(cur));
                size_t band_off = static_cast<size_t>(step * b_local_) *
                                  gpu_allocated_grid_;
                launch_3d_scatter_pair(d_band_stage_.at(cur),
                                       d_gpu_band_a + band_off,
                                       d_gpu_band_b + band_off, b_local_,
                                       work_stream_.at(cur));
            }
        }
        (void)gpuDeviceSynchronize();

        if (rem_states_ > 0) {
            size_t offset_elems =
                static_cast<size_t>(n_uniform_batches_ * batch_states_) *
                my_g_local_;
            size_t band_offset =
                static_cast<size_t>(n_uniform_batches_ * b_local_) *
                gpu_allocated_grid_;
            for (size_t p = 0; p < static_cast<size_t>(n_ranks_); ++p) {
                size_t h_off = offset_elems + static_cast<size_t>(r_sdispls_.at(p));
                size_t d_off = static_cast<size_t>(r2_sdispls_.at(p));
                size_t cnt = static_cast<size_t>(r_sendcounts_.at(p));
                for (size_t i = 0; i < cnt; ++i) {
                    h_domain_stage_.at(0)[d_off + i] =
                        static_cast<T>(h_pinned_a[h_off + i]);
                    h_domain_stage_.at(0)[d_off + cnt + i] =
                        static_cast<T>(h_pinned_b[h_off + i]);
                }
            }
            MPI_Alltoallv(h_domain_stage_.at(0), r2_sendcounts_.data(),
                          r2_sdispls_.data(), get_mpi_type<T>(),
                          h_band_stage_.at(0), r2_recvcounts_.data(),
                          r2_rdispls_.data(), get_mpi_type<T>(), comm_);

            size_t rem_pair_elems =
                2 * static_cast<size_t>(my_rem_local_) * interior_grid_;
            if (rem_pair_elems > 0) {
                (void)gpuMemcpyAsync(d_band_stage_.at(0), h_band_stage_.at(0),
                                     rem_pair_elems * sizeof(T),
                                     gpuMemcpyHostToDevice, copy_stream_.at(0));
                (void)gpuStreamSynchronize(copy_stream_.at(0));
                launch_3d_scatter_pair(d_band_stage_.at(0),
                                       d_gpu_band_a + band_offset,
                                       d_gpu_band_b + band_offset, my_rem_local_,
                                       work_stream_.at(0));
            }
            (void)gpuDeviceSynchronize();
        }
    }
    // Host-staged mixed-precision inverse transpose (T -> HighT): gathers
    // interior voxels on GPU, downloads to pinned staging memory, exchanges
    // via host MPI_Alltoallv, and upcasts to HighT into `h_pinned_domain`.
    template <typename HighT>
    void inverse_host_staged(const T *d_gpu_cartesian_band, HighT *h_pinned_domain) {
        size_t domain_batch_elems =
            static_cast<size_t>(batch_states_) * my_g_local_;
        size_t band_batch_elems =
            static_cast<size_t>(b_local_) * interior_grid_;

        if (n_uniform_batches_ > 0) {
            launch_3d_transpose(d_gpu_cartesian_band, d_band_stage_.at(0),
                                b_local_, false, work_stream_.at(0));
        }
        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            size_t nxt = static_cast<size_t>((step + 1) % 2);

            (void)gpuStreamSynchronize(work_stream_.at(cur));
            if (band_batch_elems > 0) {
                (void)gpuMemcpyAsync(h_band_stage_.at(cur), d_band_stage_.at(cur),
                                     band_batch_elems * sizeof(T),
                                     gpuMemcpyDeviceToHost, copy_stream_.at(cur));
            }
            if (step + 1 < n_uniform_batches_) {
                const T *d_nxt = d_gpu_cartesian_band +
                                 static_cast<size_t>((step + 1) * b_local_) *
                                     gpu_allocated_grid_;
                launch_3d_transpose(d_nxt, d_band_stage_.at(nxt), b_local_,
                                    false, work_stream_.at(nxt));
            }

            (void)gpuStreamSynchronize(copy_stream_.at(cur));
            MPI_Alltoallv(h_band_stage_.at(cur), u_recvcounts_.data(),
                          u_rdispls_.data(), get_mpi_type<T>(),
                          h_domain_stage_.at(cur), u_sendcounts_.data(),
                          u_sdispls_.data(), get_mpi_type<T>(), comm_);

            HighT *h_dst =
                h_pinned_domain + static_cast<size_t>(step) * domain_batch_elems;
            for (size_t i = 0; i < domain_batch_elems; ++i) {
                h_dst[i] = static_cast<HighT>(h_domain_stage_.at(cur)[i]);
            }
        }
        (void)gpuDeviceSynchronize();

        if (rem_states_ > 0) {
            size_t offset_elems =
                static_cast<size_t>(n_uniform_batches_ * batch_states_) *
                my_g_local_;
            size_t rem_elems = static_cast<size_t>(rem_states_) * my_g_local_;
            size_t band_offset =
                static_cast<size_t>(n_uniform_batches_ * b_local_) *
                gpu_allocated_grid_;
            size_t rem_band_elems =
                static_cast<size_t>(my_rem_local_) * interior_grid_;

            if (rem_band_elems > 0) {
                launch_3d_transpose(d_gpu_cartesian_band + band_offset,
                                    d_band_stage_.at(0), my_rem_local_, false,
                                    work_stream_.at(0));
                (void)gpuStreamSynchronize(work_stream_.at(0));
                (void)gpuMemcpyAsync(h_band_stage_.at(0), d_band_stage_.at(0),
                                     rem_band_elems * sizeof(T),
                                     gpuMemcpyDeviceToHost, copy_stream_.at(0));
                (void)gpuStreamSynchronize(copy_stream_.at(0));
            }
            MPI_Alltoallv(h_band_stage_.at(0), r_recvcounts_.data(),
                          r_rdispls_.data(), get_mpi_type<T>(),
                          h_domain_stage_.at(0), r_sendcounts_.data(),
                          r_sdispls_.data(), get_mpi_type<T>(), comm_);

            HighT *h_dst = h_pinned_domain + offset_elems;
            for (size_t i = 0; i < rem_elems; ++i) {
                h_dst[i] = static_cast<HighT>(h_domain_stage_.at(0)[i]);
            }
        }
    }

    // Lazily allocates a double-buffered FP64 (`HighT`) device staging slot
    // used for on-device FP64 <-> FP32 conversion during mixed-precision runs.
    template <typename HighT>
    HighT *ensure_high_stage(size_t slot) {
        size_t max_stage_states_domain = static_cast<size_t>(
            std::max(n_uniform_batches_ > 0 ? batch_states_ : 0, rem_states_));
        size_t mult = pair_enabled_ ? 2 : 1;
        size_t bytes = std::max<size_t>(
            1, mult * max_stage_states_domain * my_g_local_ * sizeof(HighT));
        if (d_high_stage_.at(slot) == nullptr) {
            (void)gpuMalloc(&d_high_stage_.at(slot), bytes);
        }
        return static_cast<HighT *>(d_high_stage_.at(slot));
    }

    // Uses 2D pitched device copies to interleave per-peer blocks of `h_a` and
    // `h_b` into `[peer_a | peer_b]` layout in `d_pair_dst` (FP64 `HighT`).
    template <typename HighT>
    void stage_pair_h2d_high(const HighT *h_a, const HighT *h_b,
                             HighT *d_pair_dst, int states_per_peer,
                             gpuStream_t stream) {
        size_t peer_bytes =
            static_cast<size_t>(states_per_peer) * my_g_local_ * sizeof(HighT);
        if (peer_bytes == 0) return;
        size_t dst_pitch = 2 * peer_bytes;
        size_t height = static_cast<size_t>(n_ranks_);
        (void)gpuMemcpy2DAsync(d_pair_dst, dst_pitch, h_a, peer_bytes,
                               peer_bytes, height, gpuMemcpyHostToDevice, stream);
        (void)gpuMemcpy2DAsync(
            reinterpret_cast<char *>(d_pair_dst) + peer_bytes, dst_pitch, h_b,
            peer_bytes, peer_bytes, height, gpuMemcpyHostToDevice, stream);
    }

    std::array<void *, 2> d_high_stage_ = {{nullptr, nullptr}};

    // Uses 2D pitched device copies to interleave per-peer blocks of `h_a` and
    // `h_b` into `[peer_a | peer_b]` layout in `d_pair_dst` (native type `T`).
    void stage_pair_h2d(const T *h_a, const T *h_b, T *d_pair_dst,
                        int states_per_peer, gpuStream_t stream) {
        size_t peer_bytes =
            static_cast<size_t>(states_per_peer) * my_g_local_ * sizeof(T);
        if (peer_bytes == 0)
            return;
        size_t dst_pitch = 2 * peer_bytes;
        size_t height = static_cast<size_t>(n_ranks_);
        (void)gpuMemcpy2DAsync(d_pair_dst, dst_pitch, h_a, peer_bytes,
                               peer_bytes, height, gpuMemcpyHostToDevice,
                               stream);
        (void)gpuMemcpy2DAsync(
            reinterpret_cast<char *>(d_pair_dst) + peer_bytes, dst_pitch, h_b,
            peer_bytes, peer_bytes, height, gpuMemcpyHostToDevice, stream);
    }

    // Launches the single-array 3D scatter (`to_cartesian == true`) or gather
    // (`to_cartesian == false`) kernel across all `n_ranks_` peer sub-boxes.
    void launch_3d_transpose(const T *src, T *dst, int b_loc, bool to_cartesian,
                             gpuStream_t stream) {
        if (b_loc <= 0 || max_g_local_ == 0)
            return;
        dim3 threads(256);
        unsigned int grid_x = static_cast<unsigned int>(
            (max_g_local_ + threads.x - 1) / threads.x);
        dim3 blocks(grid_x, static_cast<unsigned int>(n_ranks_),
                    static_cast<unsigned int>(b_loc));
        transpose_3d_cartesian_halo_kernel<T><<<blocks, threads, 0, stream>>>(
            src, dst, d_boxes_, d_elem_offsets_, n_ranks_, b_loc, Gx_, Gy_, Gz_,
            halo_.hx, halo_.hy, halo_.hz, to_cartesian);
    }

    // Launches the dual-array 3D scatter kernel to unpack interleaved paired
    // peer blocks into two ghost-padded GPU buffers (`dst_a` and `dst_b`).
    void launch_3d_scatter_pair(const T *src_pair, T *dst_a, T *dst_b,
                                int b_loc, gpuStream_t stream) {
        if (b_loc <= 0 || max_g_local_ == 0)
            return;
        dim3 threads(256);
        unsigned int grid_x = static_cast<unsigned int>(
            (max_g_local_ + threads.x - 1) / threads.x);
        dim3 blocks(grid_x, static_cast<unsigned int>(n_ranks_),
                    static_cast<unsigned int>(b_loc));
        scatter_3d_cartesian_pair_kernel<T><<<blocks, threads, 0, stream>>>(
            src_pair, dst_a, dst_b, d_boxes_, d_elem_offsets_, n_ranks_, b_loc,
            Gx_, Gy_, Gz_, halo_.hx, halo_.hy, halo_.hz);
    }

  private:
    void unstage_pair_d2h(const T *d_pair_src, T *h_a, T *h_b,
                          int states_per_peer, gpuStream_t stream) {
        size_t peer_bytes =
            static_cast<size_t>(states_per_peer) * my_g_local_ * sizeof(T);
        if (peer_bytes == 0)
            return;
        size_t src_pitch = 2 * peer_bytes;
        size_t height = static_cast<size_t>(n_ranks_);
        (void)gpuMemcpy2DAsync(h_a, peer_bytes, d_pair_src, src_pitch,
                               peer_bytes, height, gpuMemcpyDeviceToHost,
                               stream);
        (void)gpuMemcpy2DAsync(
            h_b, peer_bytes,
            reinterpret_cast<const char *>(d_pair_src) + peer_bytes, src_pitch,
            peer_bytes, height, gpuMemcpyDeviceToHost, stream);
    }

    void launch_3d_gather_pair(const T *src_a, const T *src_b, T *dst_pair,
                               int b_loc, gpuStream_t stream) {
        if (b_loc <= 0 || max_g_local_ == 0)
            return;
        dim3 threads(256);
        unsigned int grid_x = static_cast<unsigned int>(
            (max_g_local_ + threads.x - 1) / threads.x);
        dim3 blocks(grid_x, static_cast<unsigned int>(n_ranks_),
                    static_cast<unsigned int>(b_loc));
        gather_3d_cartesian_pair_kernel<T><<<blocks, threads, 0, stream>>>(
            src_a, src_b, dst_pair, d_boxes_, d_elem_offsets_, n_ranks_, b_loc,
            Gx_, Gy_, Gz_, halo_.hx, halo_.hy, halo_.hz);
    }

    void inverse_pair_remainder(const T *d_gpu_band_a, const T *d_gpu_band_b,
                                T *h_pinned_a, T *h_pinned_b) {
        size_t offset_elems =
            static_cast<size_t>(n_uniform_batches_ * batch_states_) *
            my_g_local_;
        size_t band_offset =
            static_cast<size_t>(n_uniform_batches_ * b_local_) *
            gpu_allocated_grid_;
        if (my_rem_local_ > 0) {
            launch_3d_gather_pair(
                d_gpu_band_a + band_offset, d_gpu_band_b + band_offset,
                d_band_stage_.at(0), my_rem_local_, work_stream_.at(0));
            (void)gpuStreamSynchronize(work_stream_.at(0));
        }
        MPI_Alltoallv(d_band_stage_.at(0), r2_recvcounts_.data(),
                      r2_rdispls_.data(), get_mpi_type<T>(),
                      d_domain_stage_.at(0), r2_sendcounts_.data(),
                      r2_sdispls_.data(), get_mpi_type<T>(), comm_);
        for (size_t p = 0; p < static_cast<size_t>(n_ranks_); ++p) {
            size_t h_off = offset_elems + static_cast<size_t>(r_sdispls_.at(p));
            size_t d_off = static_cast<size_t>(r2_sdispls_.at(p));
            size_t cnt = static_cast<size_t>(r_sendcounts_.at(p));
            if (cnt > 0) {
                (void)gpuMemcpyAsync(h_pinned_a + h_off,
                                     d_domain_stage_.at(0) + d_off,
                                     cnt * sizeof(T), gpuMemcpyDeviceToHost,
                                     copy_stream_.at(0));
                (void)gpuMemcpyAsync(h_pinned_b + h_off,
                                     d_domain_stage_.at(0) + d_off + cnt,
                                     cnt * sizeof(T), gpuMemcpyDeviceToHost,
                                     copy_stream_.at(0));
            }
        }
    }

    void inverse_pair_host_staged(const T *d_gpu_band_a, const T *d_gpu_band_b,
                                  T *h_pinned_a, T *h_pinned_b) {
        assert(pair_enabled_);
        size_t domain_batch_elems =
            static_cast<size_t>(batch_states_) * my_g_local_;
        size_t band_pair_elems =
            2 * static_cast<size_t>(b_local_) * interior_grid_;

        if (n_uniform_batches_ > 0) {
            launch_3d_gather_pair(d_gpu_band_a, d_gpu_band_b,
                                  d_band_stage_.at(0), b_local_,
                                  work_stream_.at(0));
        }
        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            size_t nxt = static_cast<size_t>((step + 1) % 2);

            (void)gpuStreamSynchronize(work_stream_.at(cur));
            if (band_pair_elems > 0) {
                (void)gpuMemcpyAsync(h_band_stage_.at(cur), d_band_stage_.at(cur),
                                     band_pair_elems * sizeof(T),
                                     gpuMemcpyDeviceToHost, copy_stream_.at(cur));
            }
            if (step + 1 < n_uniform_batches_) {
                size_t nxt_off =
                    static_cast<size_t>((step + 1) * b_local_) * gpu_allocated_grid_;
                launch_3d_gather_pair(d_gpu_band_a + nxt_off,
                                      d_gpu_band_b + nxt_off,
                                      d_band_stage_.at(nxt), b_local_,
                                      work_stream_.at(nxt));
            }

            (void)gpuStreamSynchronize(copy_stream_.at(cur));
            MPI_Alltoallv(h_band_stage_.at(cur), u2_recvcounts_.data(),
                          u2_rdispls_.data(), get_mpi_type<T>(),
                          h_domain_stage_.at(cur), u2_sendcounts_.data(),
                          u2_sdispls_.data(), get_mpi_type<T>(), comm_);

            size_t off = static_cast<size_t>(step) * domain_batch_elems;
            size_t peer_elems = static_cast<size_t>(b_local_) * my_g_local_;
            for (size_t p = 0; p < static_cast<size_t>(n_ranks_); ++p) {
                std::memcpy(h_pinned_a + off + p * peer_elems,
                            h_domain_stage_.at(cur) + (2 * p) * peer_elems,
                            peer_elems * sizeof(T));
                std::memcpy(h_pinned_b + off + p * peer_elems,
                            h_domain_stage_.at(cur) + (2 * p + 1) * peer_elems,
                            peer_elems * sizeof(T));
            }
        }
        (void)gpuDeviceSynchronize();

        if (rem_states_ > 0) {
            size_t offset_elems =
                static_cast<size_t>(n_uniform_batches_ * batch_states_) *
                my_g_local_;
            size_t band_offset =
                static_cast<size_t>(n_uniform_batches_ * b_local_) *
                gpu_allocated_grid_;
            size_t rem_pair_elems =
                2 * static_cast<size_t>(my_rem_local_) * interior_grid_;

            if (rem_pair_elems > 0) {
                launch_3d_gather_pair(d_gpu_band_a + band_offset,
                                      d_gpu_band_b + band_offset,
                                      d_band_stage_.at(0), my_rem_local_,
                                      work_stream_.at(0));
                (void)gpuStreamSynchronize(work_stream_.at(0));
                (void)gpuMemcpyAsync(h_band_stage_.at(0), d_band_stage_.at(0),
                                     rem_pair_elems * sizeof(T),
                                     gpuMemcpyDeviceToHost, copy_stream_.at(0));
                (void)gpuStreamSynchronize(copy_stream_.at(0));
            }
            MPI_Alltoallv(h_band_stage_.at(0), r2_recvcounts_.data(),
                          r2_rdispls_.data(), get_mpi_type<T>(),
                          h_domain_stage_.at(0), r2_sendcounts_.data(),
                          r2_sdispls_.data(), get_mpi_type<T>(), comm_);

            for (size_t p = 0; p < static_cast<size_t>(n_ranks_); ++p) {
                size_t h_off = offset_elems + static_cast<size_t>(r_sdispls_.at(p));
                size_t d_off = static_cast<size_t>(r2_sdispls_.at(p));
                size_t cnt = static_cast<size_t>(r_sendcounts_.at(p));
                if (cnt > 0) {
                    std::memcpy(h_pinned_a + h_off,
                                h_domain_stage_.at(0) + d_off, cnt * sizeof(T));
                    std::memcpy(h_pinned_b + h_off,
                                h_domain_stage_.at(0) + d_off + cnt,
                                cnt * sizeof(T));
                }
            }
        }
    }

    // Precomputes send/receive element counts and displacements for single-field
    // (u_*, r_*) and paired-field (u2_*, r2_*) MPI_Alltoallv exchanges across
    // uniform batches and any trailing remainder states.
    void build_alltoallv_tables() {
        size_t nr = static_cast<size_t>(n_ranks_);
        if (n_uniform_batches_ > 0) {
            u_sendcounts_.resize(nr);
            u_sdispls_.resize(nr);
            u_recvcounts_.resize(nr);
            u_rdispls_.resize(nr);
            u2_sendcounts_.resize(nr);
            u2_sdispls_.resize(nr);
            u2_recvcounts_.resize(nr);
            u2_rdispls_.resize(nr);
            for (size_t p = 0; p < nr; ++p) {
                size_t p_cnt = elem_offsets_.at(p + 1) - elem_offsets_.at(p);
                u_sendcounts_.at(p) = b_local_ * static_cast<int>(my_g_local_);
                u_sdispls_.at(p) = static_cast<int>(p) * u_sendcounts_.at(p);
                u_recvcounts_.at(p) = b_local_ * static_cast<int>(p_cnt);
                u_rdispls_.at(p) =
                    b_local_ * static_cast<int>(elem_offsets_.at(p));
                u2_sendcounts_.at(p) = 2 * u_sendcounts_.at(p);
                u2_sdispls_.at(p) = 2 * u_sdispls_.at(p);
                u2_recvcounts_.at(p) = 2 * u_recvcounts_.at(p);
                u2_rdispls_.at(p) = 2 * u_rdispls_.at(p);
            }
        }
        if (rem_states_ == 0) {
            my_rem_local_ = 0;
            return;
        }
        int base = rem_states_ / n_ranks_;
        int extra = rem_states_ % n_ranks_;
        my_rem_local_ = base + (rank_ < extra ? 1 : 0);
        r_sendcounts_.resize(nr);
        r_sdispls_.resize(nr);
        r_recvcounts_.resize(nr);
        r_rdispls_.resize(nr);
        r2_sendcounts_.resize(nr);
        r2_sdispls_.resize(nr);
        r2_recvcounts_.resize(nr);
        r2_rdispls_.resize(nr);
        int s_off = 0;
        for (size_t p = 0; p < nr; ++p) {
            int p_states = base + (static_cast<int>(p) < extra ? 1 : 0);
            size_t p_cnt = elem_offsets_.at(p + 1) - elem_offsets_.at(p);
            r_sendcounts_.at(p) = p_states * static_cast<int>(my_g_local_);
            r_sdispls_.at(p) = s_off;
            s_off += r_sendcounts_.at(p);
            r_recvcounts_.at(p) = my_rem_local_ * static_cast<int>(p_cnt);
            r_rdispls_.at(p) =
                my_rem_local_ * static_cast<int>(elem_offsets_.at(p));
            r2_sendcounts_.at(p) = 2 * r_sendcounts_.at(p);
            r2_sdispls_.at(p) = 2 * r_sdispls_.at(p);
            r2_recvcounts_.at(p) = 2 * r_recvcounts_.at(p);
            r2_rdispls_.at(p) = 2 * r_rdispls_.at(p);
        }
    }

    // Handles the trailing `rem_states_` wave for paired GPU-aware forward
    // transpose when `total_states_` is not an exact multiple of `batch_states_`.
    void forward_pair_remainder(const T *h_pinned_a, const T *h_pinned_b,
                                T *d_gpu_band_a, T *d_gpu_band_b) {
        size_t offset_elems =
            static_cast<size_t>(n_uniform_batches_ * batch_states_) *
            my_g_local_;
        size_t band_offset =
            static_cast<size_t>(n_uniform_batches_ * b_local_) *
            gpu_allocated_grid_;
        for (size_t p = 0; p < static_cast<size_t>(n_ranks_); ++p) {
            size_t h_off = offset_elems + static_cast<size_t>(r_sdispls_.at(p));
            size_t d_off = static_cast<size_t>(r2_sdispls_.at(p));
            size_t cnt = static_cast<size_t>(r_sendcounts_.at(p));
            if (cnt > 0) {
                (void)gpuMemcpyAsync(d_domain_stage_.at(0) + d_off,
                                     h_pinned_a + h_off, cnt * sizeof(T),
                                     gpuMemcpyHostToDevice, copy_stream_.at(0));
                (void)gpuMemcpyAsync(d_domain_stage_.at(0) + d_off + cnt,
                                     h_pinned_b + h_off, cnt * sizeof(T),
                                     gpuMemcpyHostToDevice, copy_stream_.at(0));
            }
        }
        (void)gpuStreamSynchronize(copy_stream_.at(0));
        MPI_Alltoallv(d_domain_stage_.at(0), r2_sendcounts_.data(),
                      r2_sdispls_.data(), get_mpi_type<T>(),
                      d_band_stage_.at(0), r2_recvcounts_.data(),
                      r2_rdispls_.data(), get_mpi_type<T>(), comm_);
        if (my_rem_local_ > 0) {
            launch_3d_scatter_pair(
                d_band_stage_.at(0), d_gpu_band_a + band_offset,
                d_gpu_band_b + band_offset, my_rem_local_, work_stream_.at(0));
        }
    }

    // Handles the trailing `rem_states_` wave for single-field GPU-aware forward
    // transpose.
    void forward_remainder(const T *h_pinned_domain, T *d_gpu_cartesian_band) {
        size_t offset_elems =
            static_cast<size_t>(n_uniform_batches_ * batch_states_) *
            my_g_local_;
        size_t rem_elems = static_cast<size_t>(rem_states_) * my_g_local_;
        size_t band_offset =
            static_cast<size_t>(n_uniform_batches_ * b_local_) *
            gpu_allocated_grid_;
        if (rem_elems > 0) {
            (void)gpuMemcpyAsync(d_domain_stage_.at(0),
                                 h_pinned_domain + offset_elems,
                                 rem_elems * sizeof(T), gpuMemcpyHostToDevice,
                                 copy_stream_.at(0));
            (void)gpuStreamSynchronize(copy_stream_.at(0));
        }
        MPI_Alltoallv(d_domain_stage_.at(0), r_sendcounts_.data(),
                      r_sdispls_.data(), get_mpi_type<T>(), d_band_stage_.at(0),
                      r_recvcounts_.data(), r_rdispls_.data(),
                      get_mpi_type<T>(), comm_);
        if (my_rem_local_ > 0) {
            launch_3d_transpose(d_band_stage_.at(0),
                                d_gpu_cartesian_band + band_offset,
                                my_rem_local_, true, work_stream_.at(0));
        }
    }

    // Handles the trailing `rem_states_` wave for single-field GPU-aware inverse
    // transpose.
    void inverse_remainder(const T *d_gpu_cartesian_band, T *h_pinned_domain) {
        size_t offset_elems =
            static_cast<size_t>(n_uniform_batches_ * batch_states_) *
            my_g_local_;
        size_t rem_elems = static_cast<size_t>(rem_states_) * my_g_local_;
        size_t band_offset =
            static_cast<size_t>(n_uniform_batches_ * b_local_) *
            gpu_allocated_grid_;
        if (my_rem_local_ > 0) {
            launch_3d_transpose(d_gpu_cartesian_band + band_offset,
                                d_band_stage_.at(0), my_rem_local_, false,
                                work_stream_.at(0));
            (void)gpuStreamSynchronize(work_stream_.at(0));
        }
        MPI_Alltoallv(d_band_stage_.at(0), r_recvcounts_.data(),
                      r_rdispls_.data(), get_mpi_type<T>(),
                      d_domain_stage_.at(0), r_sendcounts_.data(),
                      r_sdispls_.data(), get_mpi_type<T>(), comm_);
        if (rem_elems > 0) {
            (void)gpuMemcpyAsync(h_pinned_domain + offset_elems,
                                 d_domain_stage_.at(0), rem_elems * sizeof(T),
                                 gpuMemcpyDeviceToHost, copy_stream_.at(0));
        }
    }
    // Same-precision (`T -> T`) host-staged forward transpose fallback when
    // GPU-aware MPI is disabled.
    void forward_host_staged(const T *h_pinned_domain, T *d_gpu_cartesian_band) {
        size_t domain_batch_elems =
            static_cast<size_t>(batch_states_) * my_g_local_;
        size_t band_batch_elems =
            static_cast<size_t>(b_local_) * interior_grid_;

        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            (void)gpuStreamSynchronize(copy_stream_.at(cur));

            const T *h_send =
                h_pinned_domain + static_cast<size_t>(step) * domain_batch_elems;
            MPI_Alltoallv(h_send, u_sendcounts_.data(), u_sdispls_.data(),
                          get_mpi_type<T>(), h_band_stage_.at(cur),
                          u_recvcounts_.data(), u_rdispls_.data(),
                          get_mpi_type<T>(), comm_);

            if (band_batch_elems > 0) {
                (void)gpuMemcpyAsync(d_band_stage_.at(cur), h_band_stage_.at(cur),
                                     band_batch_elems * sizeof(T),
                                     gpuMemcpyHostToDevice, copy_stream_.at(cur));
                (void)gpuStreamSynchronize(copy_stream_.at(cur));
                T *d_dst = d_gpu_cartesian_band +
                           static_cast<size_t>(step * b_local_) *
                               gpu_allocated_grid_;
                launch_3d_transpose(d_band_stage_.at(cur), d_dst, b_local_, true,
                                    work_stream_.at(cur));
            }
        }
        (void)gpuDeviceSynchronize();

        if (rem_states_ > 0) {
            size_t offset_elems =
                static_cast<size_t>(n_uniform_batches_ * batch_states_) *
                my_g_local_;
            size_t band_offset =
                static_cast<size_t>(n_uniform_batches_ * b_local_) *
                gpu_allocated_grid_;
            size_t rem_band_elems =
                static_cast<size_t>(my_rem_local_) * interior_grid_;

            MPI_Alltoallv(h_pinned_domain + offset_elems, r_sendcounts_.data(),
                          r_sdispls_.data(), get_mpi_type<T>(),
                          h_band_stage_.at(0), r_recvcounts_.data(),
                          r_rdispls_.data(), get_mpi_type<T>(), comm_);

            if (rem_band_elems > 0) {
                (void)gpuMemcpyAsync(d_band_stage_.at(0), h_band_stage_.at(0),
                                     rem_band_elems * sizeof(T),
                                     gpuMemcpyHostToDevice, copy_stream_.at(0));
                (void)gpuStreamSynchronize(copy_stream_.at(0));
                launch_3d_transpose(d_band_stage_.at(0),
                                    d_gpu_cartesian_band + band_offset,
                                    my_rem_local_, true, work_stream_.at(0));
            }
            (void)gpuDeviceSynchronize();
        }
    }

    // Same-precision (`T -> T`) host-staged paired forward transpose fallback
    // when GPU-aware MPI is disabled: packs peer blocks of `h_pinned_a` and
    // `h_pinned_b` into pinned staging memory, runs host MPI_Alltoallv, and
    // uploads/scatters into `d_gpu_band_a` and `d_gpu_band_b`.
    void forward_pair_host_staged(const T *h_pinned_a, const T *h_pinned_b,
                                  T *d_gpu_band_a, T *d_gpu_band_b) {
        assert(pair_enabled_);
        size_t domain_batch_elems =
            static_cast<size_t>(batch_states_) * my_g_local_;
        size_t band_pair_elems =
            2 * static_cast<size_t>(b_local_) * interior_grid_;

        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            (void)gpuStreamSynchronize(copy_stream_.at(cur));

            size_t off = static_cast<size_t>(step) * domain_batch_elems;
            pack_pair_host(h_pinned_a + off, h_pinned_b + off,
                           h_domain_stage_.at(cur), b_local_);

            MPI_Alltoallv(h_domain_stage_.at(cur), u2_sendcounts_.data(),
                          u2_sdispls_.data(), get_mpi_type<T>(),
                          h_band_stage_.at(cur), u2_recvcounts_.data(),
                          u2_rdispls_.data(), get_mpi_type<T>(), comm_);

            if (band_pair_elems > 0) {
                (void)gpuMemcpyAsync(d_band_stage_.at(cur), h_band_stage_.at(cur),
                                     band_pair_elems * sizeof(T),
                                     gpuMemcpyHostToDevice, copy_stream_.at(cur));
                (void)gpuStreamSynchronize(copy_stream_.at(cur));
                size_t band_off = static_cast<size_t>(step * b_local_) *
                                  gpu_allocated_grid_;
                launch_3d_scatter_pair(d_band_stage_.at(cur),
                                       d_gpu_band_a + band_off,
                                       d_gpu_band_b + band_off, b_local_,
                                       work_stream_.at(cur));
            }
        }
        (void)gpuDeviceSynchronize();

        if (rem_states_ > 0) {
            size_t offset_elems =
                static_cast<size_t>(n_uniform_batches_ * batch_states_) *
                my_g_local_;
            size_t band_offset =
                static_cast<size_t>(n_uniform_batches_ * b_local_) *
                gpu_allocated_grid_;
            for (size_t p = 0; p < static_cast<size_t>(n_ranks_); ++p) {
                size_t h_off = offset_elems + static_cast<size_t>(r_sdispls_.at(p));
                size_t d_off = static_cast<size_t>(r2_sdispls_.at(p));
                size_t cnt = static_cast<size_t>(r_sendcounts_.at(p));
                if (cnt > 0) {
                    std::memcpy(h_domain_stage_.at(0) + d_off, h_pinned_a + h_off,
                                cnt * sizeof(T));
                    std::memcpy(h_domain_stage_.at(0) + d_off + cnt,
                                h_pinned_b + h_off, cnt * sizeof(T));
                }
            }
            MPI_Alltoallv(h_domain_stage_.at(0), r2_sendcounts_.data(),
                          r2_sdispls_.data(), get_mpi_type<T>(),
                          h_band_stage_.at(0), r2_recvcounts_.data(),
                          r2_rdispls_.data(), get_mpi_type<T>(), comm_);

            size_t rem_pair_elems =
                2 * static_cast<size_t>(my_rem_local_) * interior_grid_;
            if (rem_pair_elems > 0) {
                (void)gpuMemcpyAsync(d_band_stage_.at(0), h_band_stage_.at(0),
                                     rem_pair_elems * sizeof(T),
                                     gpuMemcpyHostToDevice, copy_stream_.at(0));
                (void)gpuStreamSynchronize(copy_stream_.at(0));
                launch_3d_scatter_pair(d_band_stage_.at(0),
                                       d_gpu_band_a + band_offset,
                                       d_gpu_band_b + band_offset, my_rem_local_,
                                       work_stream_.at(0));
            }
            (void)gpuDeviceSynchronize();
        }
    }
    // Same-precision (`T -> T`) host-staged inverse transpose fallback when
    // GPU-aware MPI is disabled: gathers interior voxels on GPU, downloads to
    // pinned staging memory, and exchanges via host MPI_Alltoallv.
    void inverse_host_staged(const T *d_gpu_cartesian_band, T *h_pinned_domain) {
        size_t domain_batch_elems =
            static_cast<size_t>(batch_states_) * my_g_local_;
        size_t band_batch_elems =
            static_cast<size_t>(b_local_) * interior_grid_;

        if (n_uniform_batches_ > 0) {
            launch_3d_transpose(d_gpu_cartesian_band, d_band_stage_.at(0),
                                b_local_, false, work_stream_.at(0));
        }
        for (int step = 0; step < n_uniform_batches_; ++step) {
            size_t cur = static_cast<size_t>(step % 2);
            size_t nxt = static_cast<size_t>((step + 1) % 2);

            (void)gpuStreamSynchronize(work_stream_.at(cur));
            if (band_batch_elems > 0) {
                (void)gpuMemcpyAsync(h_band_stage_.at(cur), d_band_stage_.at(cur),
                                     band_batch_elems * sizeof(T),
                                     gpuMemcpyDeviceToHost, copy_stream_.at(cur));
            }

            if (step + 1 < n_uniform_batches_) {
                const T *d_nxt = d_gpu_cartesian_band +
                                 static_cast<size_t>((step + 1) * b_local_) *
                                     gpu_allocated_grid_;
                launch_3d_transpose(d_nxt, d_band_stage_.at(nxt), b_local_, false,
                                    work_stream_.at(nxt));
            }

            (void)gpuStreamSynchronize(copy_stream_.at(cur));
            T *h_recv =
                h_pinned_domain + static_cast<size_t>(step) * domain_batch_elems;
            MPI_Alltoallv(h_band_stage_.at(cur), u_recvcounts_.data(),
                          u_rdispls_.data(), get_mpi_type<T>(), h_recv,
                          u_sendcounts_.data(), u_sdispls_.data(),
                          get_mpi_type<T>(), comm_);
        }
        (void)gpuDeviceSynchronize();

        if (rem_states_ > 0) {
            size_t offset_elems =
                static_cast<size_t>(n_uniform_batches_ * batch_states_) *
                my_g_local_;
            size_t band_offset =
                static_cast<size_t>(n_uniform_batches_ * b_local_) *
                gpu_allocated_grid_;
            size_t rem_band_elems =
                static_cast<size_t>(my_rem_local_) * interior_grid_;

            if (rem_band_elems > 0) {
                launch_3d_transpose(d_gpu_cartesian_band + band_offset,
                                    d_band_stage_.at(0), my_rem_local_, false,
                                    work_stream_.at(0));
                (void)gpuStreamSynchronize(work_stream_.at(0));
                (void)gpuMemcpyAsync(h_band_stage_.at(0), d_band_stage_.at(0),
                                     rem_band_elems * sizeof(T),
                                     gpuMemcpyDeviceToHost, copy_stream_.at(0));
                (void)gpuStreamSynchronize(copy_stream_.at(0));
            }
            MPI_Alltoallv(h_band_stage_.at(0), r_recvcounts_.data(),
                          r_rdispls_.data(), get_mpi_type<T>(),
                          h_pinned_domain + offset_elems, r_sendcounts_.data(),
                          r_sdispls_.data(), get_mpi_type<T>(), comm_);
        }
    }

    // Interleaves per-peer sub-box blocks of `h_a` and `h_b` on the host into
    // `[peer_0_a | peer_0_b | peer_1_a | peer_1_b | ...]` layout (type `T`).
    void pack_pair_host(const T *h_a, const T *h_b, T *h_pair_dst,
                        int states_per_peer) const {
        size_t peer_elems = static_cast<size_t>(states_per_peer) * my_g_local_;
        if (peer_elems == 0) return;
        for (size_t p = 0; p < static_cast<size_t>(n_ranks_); ++p) {
            std::memcpy(h_pair_dst + (2 * p) * peer_elems,
                        h_a + p * peer_elems, peer_elems * sizeof(T));
            std::memcpy(h_pair_dst + (2 * p + 1) * peer_elems,
                        h_b + p * peer_elems, peer_elems * sizeof(T));
        }
    }

    // Interleaves per-peer sub-box blocks of `h_a` and `h_b` (`HighT`) while
    // downcasting elementwise to `T` into `h_pair_dst`.
    template <typename HighT>
    void pack_pair_host_cast(const HighT *h_a, const HighT *h_b, T *h_pair_dst,
                             int states_per_peer) const {
        size_t peer_elems = static_cast<size_t>(states_per_peer) * my_g_local_;
        if (peer_elems == 0) return;
        for (size_t p = 0; p < static_cast<size_t>(n_ranks_); ++p) {
            const HighT *src_a = h_a + p * peer_elems;
            const HighT *src_b = h_b + p * peer_elems;
            T *dst_a = h_pair_dst + (2 * p) * peer_elems;
            T *dst_b = h_pair_dst + (2 * p + 1) * peer_elems;
            for (size_t i = 0; i < peer_elems; ++i) {
                dst_a[i] = static_cast<T>(src_a[i]);
                dst_b[i] = static_cast<T>(src_b[i]);
            }
        }
    }

#if GPU_AWARE_MPI
    bool gpu_aware_mpi_ = true;                          // Use device-direct MPI_Alltoallv
#else
    bool gpu_aware_mpi_ = false;                         // Use pinned-host-staged MPI_Alltoallv
#endif
    std::array<T *, 2> h_domain_stage_ = {{nullptr, nullptr}}; // Pinned host domain staging buffers
    std::array<T *, 2> h_band_stage_ = {{nullptr, nullptr}};   // Pinned host band staging buffers
    MPI_Comm comm_ = MPI_COMM_NULL;                            // Duplicated grid MPI communicator
    int n_ranks_ = 0;                                          // Total ranks in comm_
    int rank_ = 0;                                             // This rank's ID in comm_
    int total_states_ = 0;                                     // Total states in the block to transpose
    int batch_states_ = 0;                                     // States exchanged per uniform MPI wave
    int b_local_ = 0;                                          // Local band states per rank per uniform wave
    int n_uniform_batches_ = 0;                                // Number of full uniform waves
    int rem_states_ = 0;                                       // Remainder states after uniform waves
    int my_rem_local_ = 0;                                     // Remainder band states owned by this rank
    int Nx_ = 0, Ny_ = 0, Nz_ = 0;                             // Global interior coarse-grid dimensions
    int Gx_ = 0, Gy_ = 0, Gz_ = 0;                             // Ghost-padded global grid dimensions
    SubBox3D my_box_{};                                        // This rank's interior 3D sub-box
    Halo3D halo_{};                                            // Ghost-halo padding along X, Y, Z
    bool pair_enabled_ = true;                                 // True if 2x paired buffers are allocated
    size_t my_g_local_ = 0;                                    // Voxels in this rank's local sub-box
    size_t max_g_local_ = 0;                                   // Max voxels across all ranks' sub-boxes
    size_t interior_grid_ = 0;                                 // Total global interior voxels (Nx*Ny*Nz)
    size_t gpu_allocated_grid_ = 0;                            // Total padded global voxels (Gx*Gy*Gz)
    std::vector<SubBox3D> boxes_;                              // All ranks' 3D sub-boxes (host)
    std::vector<size_t> elem_offsets_;                         // Prefix sum of peer sub-box voxel counts
    SubBox3D *d_boxes_ = nullptr;                              // Device copy of boxes_
    size_t *d_elem_offsets_ = nullptr;                         // Device copy of elem_offsets_
    std::array<T *, 2> d_domain_stage_ = {{nullptr, nullptr}}; // Double-buffered device domain staging
    std::array<T *, 2> d_band_stage_ = {{nullptr, nullptr}};   // Double-buffered device band staging
    std::shared_ptr<TransposerStageShare> stage_share_;       // Staging shared with the other-precision transposer
    std::array<gpuStream_t, 2> copy_stream_ = {{nullptr, nullptr}}; // H2D / D2H DMA streams
    std::array<gpuStream_t, 2> work_stream_ = {{nullptr, nullptr}}; // Scatter / gather compute streams
    std::vector<int> u_sendcounts_, u_sdispls_, u_recvcounts_, u_rdispls_;     // Uniform single-field tables
    std::vector<int> u2_sendcounts_, u2_sdispls_, u2_recvcounts_, u2_rdispls_; // Uniform paired-field tables
    std::vector<int> r_sendcounts_, r_sdispls_, r_recvcounts_, r_rdispls_;     // Remainder single-field tables
    std::vector<int> r2_sendcounts_, r2_sdispls_, r2_recvcounts_, r2_rdispls_; // Remainder paired-field tables
};


