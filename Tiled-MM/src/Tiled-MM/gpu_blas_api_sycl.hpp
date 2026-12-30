#pragma once
// oneMKL implementation of the BLAS subset that Tiled-MM uses.
#include <Tiled-MM/gpu_runtime_api.hpp>

#include <complex>
#include <oneapi/mkl/blas.hpp>

namespace gpu {
namespace blas_api {

// Counterpart of cublasHandle_t: remembers the stream to submit to (null: default queue).
struct sycl_blas_handle {
  runtime_api::StreamType stream = nullptr;
};

using HandleType = sycl_blas_handle*;
using StatusType = runtime_api::StatusType;
using OperationType = oneapi::mkl::transpose;
using ComplexFloatType = std::complex<float>;
using ComplexDoubleType = std::complex<double>;

namespace operation {
constexpr auto None = oneapi::mkl::transpose::nontrans;
constexpr auto Transpose = oneapi::mkl::transpose::trans;
constexpr auto ConjugateTranspose = oneapi::mkl::transpose::conjtrans;
}  // namespace operation

namespace status {
constexpr StatusType Success = runtime_api::status::Success;
inline const char* get_string(StatusType error) { return runtime_api::get_error_string(error); }
}  // namespace status

inline StatusType create(HandleType* handle) {
  *handle = new sycl_blas_handle;
  return status::Success;
}

inline StatusType destroy(HandleType handle) {
  delete handle;
  return status::Success;
}

inline StatusType set_stream(HandleType handle, runtime_api::StreamType stream) {
  handle->stream = stream;
  return status::Success;
}

// alpha and beta are read before the call returns, as in cuBLAS with host scalars: callers pass
// pointers to locals, which are gone by the time the queued gemm runs.
template <typename T>
inline StatusType gemm(HandleType handle, OperationType op_a, OperationType op_b, int m, int n,
                       int k, const T* alpha, const T* a, int ld_a, const T* b, int ld_b,
                       const T* beta, T* c, int ld_c) {
  return runtime_api::detail::guard([&] {
    oneapi::mkl::blas::column_major::gemm(runtime_api::get_queue(handle->stream), op_a, op_b, m, n,
                                          k, T(*alpha), a, ld_a, b, ld_b, T(*beta), c, ld_c);
  });
}

template <typename... ARGS>
inline StatusType sgemm(ARGS... args) { return gemm<float>(args...); }
template <typename... ARGS>
inline StatusType dgemm(ARGS... args) { return gemm<double>(args...); }
template <typename... ARGS>
inline StatusType cgemm(ARGS... args) { return gemm<std::complex<float>>(args...); }
template <typename... ARGS>
inline StatusType zgemm(ARGS... args) { return gemm<std::complex<double>>(args...); }

}  // namespace blas_api
}  // namespace gpu
