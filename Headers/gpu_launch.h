#pragma once
// Kernel launch and block shared memory for all GPU back ends, from one kernel source:
//   GPU_LAUNCH((kernel<T, H>), grid, block, shmem, stream, args...)   (kernel parenthesized)
//   GPU_SHARED_ARRAY(T, name, N)                                     (static block shared array)
// HIP and CUDA expand to <<<...>>> and __shared__; SYCL maps them in gpu_sycl_runtime.h, which also
// maps threadIdx, blockIdx, blockDim, gridDim, __syncthreads and the gpu* runtime calls.
#if SYCL_ENABLED
    #include "gpu_sycl_runtime.h"
#elif HIP_ENABLED || CUDA_ENABLED
    #ifndef GPU_STRIP
    #define GPU_STRIP(...) __VA_ARGS__
    #endif
    #ifndef GPU_LAUNCH
    #define GPU_LAUNCH(kernel, grid, block, shmem, stream, ...) \
        GPU_STRIP kernel<<<(grid), (block), (shmem), (stream)>>>(__VA_ARGS__)
    #endif
    #ifndef GPU_SHARED_ARRAY
    #define GPU_SHARED_ARRAY(T, name, N) __shared__ T name[N]
    #endif
    // Kernel parameter of a large argument (GPU_BIG_ARG), how a launch passes it (GPU_BIG_ARG_PASS)
    // and how the kernel reads it (GPU_BIG_ARG_REF). HIP passes it by value. CUDA passes arguments
    // over 4000 bytes through device memory: the larger by-value limit of CUDA 12.1 needs Volta or
    // newer and a 12.1 driver, and a launch that exceeds the limit fails without running the kernel.
    // The CustomStencil tables are 3.4 KB with real weights but 4.7 KB with complex weights, so only
    // k-point runs exceeded 4 KB (wrong energies on CUDA with coalesce_type="full" and k-points).
    #if CUDA_ENABLED
        #include <cuda_runtime.h>
        #include <cstdio>
        #include <cstdlib>
        #include <map>
        #include <mutex>
        #include <thread>
        #include <tuple>
        #include <type_traits>
        #include <utility>
        namespace gpu_big {
        constexpr size_t by_value_limit = 4000;
        template <class T> struct dev_arg { const T *p; };
        template <class T>
        using param_t = std::conditional_t<(sizeof(T) > by_value_limit), dev_arg<T>, T>;

        // One device buffer per (stream, host thread, size). The copy and the kernel that reads it are
        // in the same stream, so the next copy into the buffer runs after that kernel has finished.
        // cudaMemcpyAsync from pageable memory returns once the source has been staged, so the host
        // argument may be a temporary.
        inline void *stream_buffer(cudaStream_t s, size_t n)
        {
            static std::mutex m;
            static std::map<std::tuple<cudaStream_t, std::thread::id, size_t>, void *> bufs;
            std::lock_guard<std::mutex> g(m);
            auto key = std::make_tuple(s, std::this_thread::get_id(), n);
            auto it = bufs.find(key);
            if(it != bufs.end()) return it->second;
            void *d = nullptr;
            if(cudaMalloc(&d, n) != cudaSuccess)
            {
                std::fprintf(stderr, "gpu_big: cudaMalloc of %zu bytes failed\n", n);
                std::abort();
            }
            bufs.emplace(key, d);
            return d;
        }
        template <class T> inline param_t<T> pass(const T &a, cudaStream_t s)
        {
            if constexpr (sizeof(T) > by_value_limit)
            {
                static_assert(std::is_trivially_copyable_v<T>, "large kernel arguments must be trivially copyable");
                void *d = stream_buffer(s, sizeof(T));
                if(cudaMemcpyAsync(d, &a, sizeof(T), cudaMemcpyHostToDevice, s) != cudaSuccess)
                {
                    std::fprintf(stderr, "gpu_big: copy of a %zu byte kernel argument failed\n", sizeof(T));
                    std::abort();
                }
                return dev_arg<T>{static_cast<const T *>(d)};
            }
            else
                return a;
        }
        template <class T> __host__ __device__ inline const T &ref(const T &a) { return a; }
        template <class T> __host__ __device__ inline const T &ref(const dev_arg<T> &a) { return *a.p; }
        }  // namespace gpu_big
        #ifndef GPU_BIG_ARG
        #define GPU_BIG_ARG(...) gpu_big::param_t<__VA_ARGS__>
        #endif
        #define GPU_BIG_ARG_PASS(x, stream) gpu_big::pass((x), (stream))
        #define GPU_BIG_ARG_REF(x) gpu_big::ref(x)
        // A launch that cannot run (bad configuration, argument limits) reports an error here instead of
        // silently skipping the kernel.
        #define GPU_CHECK_LAUNCH(name) \
            do { cudaError_t gpu_e_ = cudaGetLastError(); \
                 if(gpu_e_ != cudaSuccess) { \
                     std::fprintf(stderr, "GPU launch of %s failed: %s\n", (name), cudaGetErrorString(gpu_e_)); \
                     std::abort(); } } while(0)
    #else
        #ifndef GPU_BIG_ARG
        #define GPU_BIG_ARG(...) __VA_ARGS__
        #endif
        #define GPU_BIG_ARG_PASS(x, stream) (x)
        #define GPU_BIG_ARG_REF(x) (x)
        #define GPU_CHECK_LAUNCH(name) do { } while(0)
    #endif
#endif
