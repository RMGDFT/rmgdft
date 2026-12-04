#pragma once

#ifndef GPU_FUNCS_H
#define GPU_FUNCS_H 1

#define RMG_Prolong_const_only 1
#include "Prolong.h"

#include <complex>
template <typename T>
struct fdparms_o8 {
    T a0;
    T gpt1x;
    T gpt2x;
    T gpt3x;
    T gpt4x;

    T gmt1x;
    T gmt2x;
    T gmt3x;
    T gmt4x;

    T gpt1y;
    T gpt2y;
    T gpt3y;
    T gpt4y;

    T gmt1y;
    T gmt2y;
    T gmt3y;
    T gmt4y;

    T gpt1xy;
    T gpt2xy;
    T gpt3xy;
    T gpt4xy;

    T gmt1xy;
    T gmt2xy;
    T gmt3xy;
    T gmt4xy;

    T gpt1xz;
    T gpt2xz;
    T gpt3xz;
    T gpt4xz;

    T gmt1xz;
    T gmt2xz;
    T gmt3xz;
    T gmt4xz;

    T gpt1nxz;
    T gpt2nxz;
    T gpt3nxz;
    T gpt4nxz;

    T gmt1nxz;
    T gmt2nxz;
    T gmt3nxz;
    T gmt4nxz;

    T gpt1nxy;
    T gpt2nxy;
    T gpt3nxy;
    T gpt4nxy;

    T gmt1nxy;
    T gmt2nxy;
    T gmt3nxy;
    T gmt4nxy;

    T gpt1z;
    T gpt2z;
    T gpt3z;
    T gpt4z;

    T gmt1z;
    T gmt2z;
    T gmt3z;
    T gmt4z;

    T gpt1yz;
    T gpt2yz;
    T gpt3yz;
    T gpt4yz;

    T gmt1yz;
    T gmt2yz;
    T gmt3yz;
    T gmt4yz;

    T gpt1nyz;
    T gpt2nyz;
    T gpt3nyz;
    T gpt4nyz;

    T gmt1nyz;
    T gmt2nyz;
    T gmt3nyz;
    T gmt4nyz;

    T gpt1xh;
    T gpt2xh;
    T gpt3xh;
    T gpt4xh;

    T gmt1xh;
    T gmt2xh;
    T gmt3xh;
    T gmt4xh;
};

int getThreadId(void);
int getThreadNum(void);

#if CUDA_ENABLED
#include <cublas_v2.h>
#include <cuComplex.h>

void init_cuda_fd(int max_threads, size_t bufsize);
void GpuFill(double *dptr, int n, double fillval);
void GpuNegate(double *dx, int incx, double *dy, int incy, int n);
void GpuProductBr(double *in1, double *in2, double *out, int n, int k);
void GpuProductBr(std::complex<double> *in1, std::complex<double> *in2, double *out, int n, int k);
void GpuProductBr(float *in1, float *in2, float *out, int n, int k);
void GpuProductBr(std::complex<float> *in1, std::complex<float> *in2, float *out, int n, int k);
void gramsch_update_psi(double *V,
                        double *C,
                        int N,
                        int eig_start,
                        int eig_stop,
                        cublasHandle_t cublasH);
void GpuEleMul(double *dx, double *dy, int n, cudaStream_t stream);
void GpuEleMul(double *dx, std::complex<double> *dy, int n, cudaStream_t stream);
void GpuEleMul(double *dx, std::complex<float> *dy, int n, cudaStream_t stream);
template <typename T>
void app8_del2_gpu(T * __restrict__ a,
                   T *b,
                   const int dimx,
                   const int dimy,
                   const int dimz,
                   const fdparms_o8<T> &c);
cudaStream_t getGpuStream(void);
template <typename T>
void init_gpu_prolong(int dimx, int dimy, int dimz);

template <typename T, int images>
void prolong_ortho_gpu_internal(double *full,
               T *half,
               const int dimx,
               const int dimy,
               const int dimz,
               double scale,
               int smem_limit,
               double a[MAX_PROLONG_RATIO][MAX_PROLONG_ORDER]);
template <typename T, int images>
void prolong_hex_gpu_internal(double *full,
               T *half,
               const int dimx,
               const int dimy,
               const int dimz,
               const int type,
               double scale,
               int smem_limit,
               double a[MAX_PROLONG_RATIO][MAX_PROLONG_ORDER]);

template <typename TypeV>
void GpuVxc_x_psi_noncoll(std::complex<TypeV> *psi, std::complex<TypeV> *xpsi, TypeV *vxc, int pbasis, int num_states);

void GpuRhomatrixConvert(double *rho_matrix_dev, double *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuRhomatrixConvert(float *rho_matrix_dev, double *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuRhomatrixConvert(double *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuRhomatrixConvert(float *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuRhomatrixConvert(std::complex<double> *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuRhomatrixConvert(std::complex<float> *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuCommuteMatrix(int M, int num_rows, int my_rank, std::complex<double> alpha, std::complex<double> *dP, std::complex<double> *C);

void GpuTiledM_transpose(int M, int num_rows, int my_rank, double *C, double *C_glob);
void gpu_copy_and_convert(double* d_in, float* d_out, size_t n);
void gpu_copy_and_convert(float* d_in, double* d_out, size_t n);
void gpu_copy_and_convert(std::complex<double> *d_in, std::complex<float> *d_out, size_t n);
void gpu_copy_and_convert(std::complex<float> *d_in, std::complex<double> *d_out, size_t n);
void gpu_pack_diagonal(double *matrix, double *diagonal, size_t n);
void gpu_scatter_diagonal(double *matrix, double *diagonal, size_t n);
void gpu_pack_diagonal(std::complex<double> *matrix, std::complex<double> *diagonal, size_t n);
void gpu_scatter_diagonal(std::complex<double> *matrix, std::complex<double> *diagonal, size_t n);
void gpuPackSqToUpTr(double *matrix, float *packed, size_t N);
void gpuUnPackTrToSq(double *matrix, float *packed, size_t N);
void gpuPackSqToUpTr(std::complex<double> *matrix, std::complex<float> *packed, size_t N);
void gpuUnPackTrToSq(std::complex<double> *matrix, std::complex<float> *packed, size_t N);
template <typename T>
void gpu_psi_gather(T *block_matrix, T *distAij, int this_block_size_row, int nstates, int num_blocks, 
                    int nb, int mb, int mxllda, int ib, int myrow, int mycol, int nprow, int npcol);

#endif

#if HIP_ENABLED
#include <hip/hip_runtime.h>
#include <hip/hip_complex.h>
void init_hip_fd(int max_threads, size_t bufsize);
void GpuFill(double *dptr, int n, double fillval);
void GpuProductBr(double *in1, double *in2, double *out, int n, int k);
void GpuProductBr(std::complex<double> *in1, std::complex<double> *in2, double *out, int n, int k);
void GpuProductBr(float *in1, float *in2, float *out, int n, int k);
void GpuProductBr(std::complex<float> *in1, std::complex<float> *in2, float *out, int n, int k);
void GpuNegate(double *dx, int incx, double *dy, int incy, int n);
void GpuEleMul(double *dx, double *dy, int n, hipStream_t stream);
void GpuEleMul(double *dx, std::complex<double> *dy, int n, hipStream_t stream);
void GpuEleMul(double *dx, std::complex<float> *dy, int n, hipStream_t stream);
template <typename T>
void app8_del2_gpu(T * __restrict__ a,
        T *b,
        const int dimx,
        const int dimy,
        const int dimz,
        const fdparms_o8<T> &c);
hipStream_t getGpuStream(void);
template <typename T>
void init_gpu_prolong(int dimx, int dimy, int dimz);

template <typename T, int images>
void prolong_ortho_gpu_internal(double *full,
        T *half,
        const int dimx,
        const int dimy,
        const int dimz,
        double scale,
        int smem_limit,
        double a[MAX_PROLONG_RATIO][MAX_PROLONG_ORDER]);

template <typename T, int images>
void prolong_hex_gpu_internal(double *full,
        T *half,
        const int dimx,
        const int dimy,
        const int dimz,
        const int type,
        double scale,
        int smem_limit,
        double a[MAX_PROLONG_RATIO][MAX_PROLONG_ORDER]);
template <typename TypeV>
void GpuVxc_x_psi_noncoll(std::complex<TypeV> *psi, std::complex<TypeV> *xpsi, TypeV *vxc, int pbasis, int num_states);
void GpuRhomatrixConvert(double *rho_matrix_dev, double *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuRhomatrixConvert(float *rho_matrix_dev, double *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuRhomatrixConvert(double *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuRhomatrixConvert(float *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuRhomatrixConvert(std::complex<double> *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuRhomatrixConvert(std::complex<float> *rho_matrix_dev, std::complex<double> *rho_matrix, double *occ_dev, int numst, int myrank, int nprocs);
void GpuCommuteMatrix(int M, int num_rows, int my_rank, std::complex<double> alpha, std::complex<double> *dP, std::complex<double> *C);

void GpuTiledM_transpose(int M, int num_rows, int my_rank, double *C, double *C_glob);
void gpu_copy_and_convert(double* d_in, float* d_out, size_t n);
void gpu_copy_and_convert(float* d_in, double* d_out, size_t n);
void gpu_copy_and_convert(std::complex<double> *d_in, std::complex<float> *d_out, size_t n);
void gpu_copy_and_convert(std::complex<float> *d_in, std::complex<double> *d_out, size_t n);
void gpu_pack_diagonal(double *matrix, double *diagonal, size_t n);
void gpu_scatter_diagonal(double *matrix, double *diagonal, size_t n);
void gpu_pack_diagonal(std::complex<double> *matrix, std::complex<double> *diagonal, size_t n);
void gpu_scatter_diagonal(std::complex<double> *matrix, std::complex<double> *diagonal, size_t n);
void gpuPackSqToUpTr(double *matrix, float *packed, size_t N);
void gpuUnPackTrToSq(double *matrix, float *packed, size_t N);
void gpuPackSqToUpTr(std::complex<double> *matrix, std::complex<float> *packed, size_t N);
void gpuUnPackTrToSq(std::complex<double> *matrix, std::complex<float> *packed, size_t N);
template <typename T>
void gpu_psi_gather(T *block_matrix, T *distAij, int this_block_size_row, int nstates, int num_blocks, 
                    int nb, int mb, int mxllda, int ib, int myrow, int mycol, int nprow, int npcol);

#endif

#if SYCL_ENABLED
#include <CL/sycl.hpp>
#include "oneapi/mkl/vm.hpp"
#include <sycl/queue.hpp>

void GpuEleMul(double *dx, std::complex<double> *dy, int n, sycl::queue &Q);
void GpuEleMul(double *dx, std::complex<float> *dy, int n, sycl::queue &Q);
#endif
#endif
