#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>
#include <mpi.h>

#if defined(__HIP_PLATFORM_AMD__) || defined(HIP_ENABLED)
#include <hip/hip_runtime.h>
using GpuStreamT = hipStream_t;
#elif defined(__CUDACC__) || defined(CUDA_ENABLED)
#include <cuda_runtime.h>
using GpuStreamT = cudaStream_t;
#else
using GpuStreamT = void *;
#endif

namespace rmg {

enum class ProlongLattice {
    LATTICE_ORTHO = 0,
    LATTICE_HEXAGONAL = 1,
    LATTICE_HEXAGONAL2 = 2,
    LATTICE_CUBIC_BC = 3,
    LATTICE_CUBIC_FC = 4
};

enum class ProlongPrecision {
    FP32 = 0,
    FP64 = 1
};

struct GridHalo3D {
    int hx = 0;
    int hy = 0;
    int hz = 0;
};

class ProlongGpuBatch {
public:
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

    void begin_accumulation(bool noncollinear, GpuStreamT stream = nullptr);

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

    void finalize_and_scatter(
        double *d_rho_sub,
        bool add_to_existing_rho = false,
        GpuStreamT stream = nullptr);

    void release_accumulation_buffers();

    size_t get_bucket_stride() const { return bucket_stride_; }
    int get_my_fine_nx() const { return my_fine_nx_; }
    int get_my_fine_ny() const { return my_fine_ny_; }
    int get_my_fine_nz() const { return my_fine_nz_; }

private:
    int order_;
    double cmix_;
    ProlongLattice lattice_;
    int cnx_, cny_, cnz_;
    int fnx_, fny_, fnz_;
    int pex_, pey_, pez_;
    int n_ranks_, my_rank_;
    MPI_Comm grid_comm_;
    bool use_gpu_aware_mpi_;

    int band_z0_, band_nz_;
    int cband_z0_, cband_nz_;
    int halo_c_;
    int padded_cz0_, padded_cnz_;
    int my_fine_nx_, my_fine_ny_, my_fine_nz_;
    size_t bucket_stride_;
    bool noncollinear_;

    std::vector<int> fine_dims_;
    std::vector<int> fine_offs_;

    int *d_map_x_ = nullptr;
    int *d_map_y_ = nullptr;
    int *d_map_z_ = nullptr;
    int *d_grid_rank_ = nullptr;
    double *d_w1d_ = nullptr;
    double *d_rho_band_ = nullptr;
    double *d_rho_send_ = nullptr;
    double *d_rho_recv_ = nullptr;

    std::vector<double> h_rho_send_;
    std::vector<double> h_rho_recv_;
};

} // namespace rmg

