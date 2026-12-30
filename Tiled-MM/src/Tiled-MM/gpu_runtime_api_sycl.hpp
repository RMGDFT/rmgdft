#pragma once
// SYCL/oneAPI implementation of the subset of the CUDA/HIP runtime API that Tiled-MM uses.
//  - a stream is an in-order sycl::queue; the null stream is the default queue
//  - an event is a sycl::event; one that was never recorded counts as complete, as in CUDA/HIP
//  - exceptions are turned into status codes; the message is available from get_error_string
#include <sycl/sycl.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <mutex>
#include <string>
#include <vector>

namespace gpu {
namespace runtime_api {

using StatusType = int;
using StreamType = sycl::queue*;
using EventType = sycl::event*;

namespace status {
constexpr StatusType Success = 0;
constexpr StatusType ErrorMemoryAllocation = 2;
constexpr StatusType ErrorUnknown = 999;
}  // namespace status

namespace flag {
constexpr unsigned HostRegisterDefault = 0;
constexpr unsigned StreamDefault = 0;
constexpr unsigned StreamNonBlocking = 1;
constexpr unsigned EventDefault = 0;
constexpr unsigned EventDisableTiming = 2;
// USM copies infer their direction from the pointers; these keep the call sites unchanged
constexpr int MemcpyHostToDevice = 1;
constexpr int MemcpyDeviceToHost = 2;
constexpr int MemcpyDeviceToDevice = 3;
}  // namespace flag

namespace detail {

inline void rethrow_async(sycl::exception_list errors) {
  for (auto& e : errors) std::rethrow_exception(e);
}

struct state {
  std::mutex mutex;
  sycl::queue* default_queue = nullptr;
  std::vector<sycl::queue*> queues;  // all live streams, for device_synchronize
};

// Never destroyed: handles with static storage duration may outlive any other static object.
inline state& get_state() {
  static state* s = new state;
  return *s;
}

inline std::string& last_error() {
  static thread_local std::string msg = "no error";
  return msg;
}

template <typename F>
inline StatusType guard(F&& f) {
  try {
    f();
    return status::Success;
  } catch (std::exception const& e) {
    last_error() = e.what();
  } catch (...) {
    last_error() = "unknown SYCL error";
  }
  return status::ErrorUnknown;
}

}  // namespace detail

inline sycl::queue& default_queue() {
  auto& s = detail::get_state();
  std::lock_guard<std::mutex> lock(s.mutex);
  if (!s.default_queue) {
    s.default_queue = new sycl::queue(sycl::default_selector_v, detail::rethrow_async,
                                      sycl::property::queue::in_order());
  }
  return *s.default_queue;
}

// Use the device and context of q. Device memory is only valid within one context, so an
// application that has its own queue must call this before it creates the first mm_handle.
inline void set_default_queue(sycl::queue const& q) {
  auto& s = detail::get_state();
  std::lock_guard<std::mutex> lock(s.mutex);
  delete s.default_queue;
  s.default_queue = new sycl::queue(q.get_context(), q.get_device(), detail::rethrow_async,
                                    sycl::property::queue::in_order());
}

inline sycl::queue& get_queue(StreamType stream) { return stream ? *stream : default_queue(); }

// ---- streams ----
inline StatusType stream_create_with_flags(StreamType* stream, unsigned) {
  return detail::guard([&] {
    auto& d = default_queue();
    *stream = new sycl::queue(d.get_context(), d.get_device(), detail::rethrow_async,
                              sycl::property::queue::in_order());
    auto& s = detail::get_state();
    std::lock_guard<std::mutex> lock(s.mutex);
    s.queues.push_back(*stream);
  });
}

inline StatusType stream_synchronize(StreamType stream) {
  return detail::guard([&] { get_queue(stream).wait_and_throw(); });
}

inline StatusType stream_destroy(StreamType stream) {
  auto status = stream_synchronize(stream);
  auto& s = detail::get_state();
  std::lock_guard<std::mutex> lock(s.mutex);
  s.queues.erase(std::remove(s.queues.begin(), s.queues.end(), stream), s.queues.end());
  delete stream;
  return status;
}

inline StatusType device_synchronize() {
  return detail::guard([&] {
    default_queue().wait_and_throw();
    std::vector<sycl::queue> queues;
    {
      auto& s = detail::get_state();
      std::lock_guard<std::mutex> lock(s.mutex);
      for (auto* q : s.queues) queues.push_back(*q);
    }
    for (auto& q : queues) q.wait_and_throw();
  });
}

// ---- events ----
inline StatusType event_create_with_flags(EventType* event, unsigned) {
  return detail::guard([&] { *event = new sycl::event; });
}

inline StatusType event_destroy(EventType event) {
  delete event;
  return status::Success;
}

inline StatusType event_record(EventType event, StreamType stream) {
  return detail::guard([&] { *event = get_queue(stream).ext_oneapi_submit_barrier(); });
}

inline StatusType stream_wait_event(StreamType stream, EventType event, unsigned) {
  return detail::guard([&] { get_queue(stream).ext_oneapi_submit_barrier({*event}); });
}

inline StatusType event_synchronize(EventType event) {
  return detail::guard([&] { event->wait_and_throw(); });
}

// needs profiling-enabled queues, and Tiled-MM creates all its events with EventDisableTiming
inline StatusType event_elapsed_time(float*, EventType, EventType) {
  detail::last_error() = "event timing is not supported by the SYCL backend";
  return status::ErrorUnknown;
}

// ---- memory ----
inline StatusType malloc(void** ptr, std::size_t bytes) {
  auto status = detail::guard([&] { *ptr = sycl::malloc_device(bytes, default_queue()); });
  if (status == status::Success && !*ptr && bytes) {
    detail::last_error() = "sycl::malloc_device failed for " + std::to_string(bytes) + " bytes";
    return status::ErrorMemoryAllocation;
  }
  return status;
}

inline StatusType host_alloc(void** ptr, std::size_t bytes, unsigned) {
  auto status = detail::guard([&] { *ptr = sycl::malloc_host(bytes, default_queue()); });
  if (status == status::Success && !*ptr && bytes) {
    detail::last_error() = "sycl::malloc_host failed for " + std::to_string(bytes) + " bytes";
    return status::ErrorMemoryAllocation;
  }
  return status;
}

// sycl::free does not wait for work that uses the memory; cudaFree and hipFree do
inline StatusType free(void* ptr) {
  auto status = device_synchronize();
  auto status_free = detail::guard([&] { sycl::free(ptr, default_queue()); });
  return status != status::Success ? status : status_free;
}

// Importing host memory only speeds up copies, and only Level Zero implements it.
inline bool can_import_host_memory() {
  return default_queue().get_backend() == sycl::backend::ext_oneapi_level_zero;
}

inline StatusType host_register(void* ptr, std::size_t bytes, unsigned) {
  if (!can_import_host_memory()) return status::Success;
  return detail::guard([&] {
    sycl::ext::oneapi::experimental::prepare_for_device_copy(ptr, bytes, default_queue());
  });
}

inline StatusType host_unregister(void* ptr) {
  if (!can_import_host_memory()) return status::Success;
  return detail::guard(
      [&] { sycl::ext::oneapi::experimental::release_from_device_copy(ptr, default_queue()); });
}

inline StatusType memcpy_async(void* dst, const void* src, std::size_t bytes, int,
                               StreamType stream) {
  return detail::guard([&] { get_queue(stream).memcpy(dst, src, bytes); });
}

inline StatusType memcpy(void* dst, const void* src, std::size_t bytes, int) {
  return detail::guard([&] {
    auto& q = default_queue();
    q.memcpy(dst, src, bytes);
    q.wait_and_throw();
  });
}

namespace detail {

// Copies on the device. The pitches, the width and the pointers are multiples of sizeof(Word).
template <typename Word>
inline void copy_2d_kernel(sycl::queue& q, void* dst, std::size_t dst_pitch, const void* src,
                           std::size_t src_pitch, std::size_t width, std::size_t height) {
  auto* d = static_cast<Word*>(dst);
  auto* s = static_cast<const Word*>(src);
  const std::size_t dp = dst_pitch / sizeof(Word), sp = src_pitch / sizeof(Word);
  q.parallel_for(sycl::range<2>(height, width / sizeof(Word)), [=](sycl::id<2> i) {
    d[i[0] * dp + i[1]] = s[i[0] * sp + i[1]];
  });
}

template <typename Word>
inline bool multiple_of(void* dst, const void* src, std::size_t a, std::size_t b, std::size_t c) {
  return (reinterpret_cast<std::uintptr_t>(dst) | reinterpret_cast<std::uintptr_t>(src) | a | b |
          c) % sizeof(Word) == 0;
}

}  // namespace detail

// ext_oneapi_memcpy2d is very slow between host and device on Level Zero: unless the backend has
// native 2D copies, which are off by default, it submits one copy and one event for each row (here a
// matrix column) and then waits for all of them. So use a single copy for contiguous data and a
// kernel when the device can access both sides. Only ordinary (malloc) host memory is left to it.
inline StatusType memcpy_2d_async(void* dst, std::size_t dst_pitch, const void* src,
                                  std::size_t src_pitch, std::size_t width, std::size_t height,
                                  int, StreamType stream) {
  return detail::guard([&] {
    if (width == 0 || height == 0) return;
    auto& q = get_queue(stream);
    if (height == 1 || (dst_pitch == width && src_pitch == width)) {
      q.memcpy(dst, src, width * height);
      return;
    }
    auto context = q.get_context();
    const bool on_device = sycl::get_pointer_type(dst, context) != sycl::usm::alloc::unknown &&
                           sycl::get_pointer_type(src, context) != sycl::usm::alloc::unknown;
    if (on_device && detail::multiple_of<std::uint64_t>(dst, src, dst_pitch, src_pitch, width)) {
      detail::copy_2d_kernel<std::uint64_t>(q, dst, dst_pitch, src, src_pitch, width, height);
    } else if (on_device &&
               detail::multiple_of<std::uint32_t>(dst, src, dst_pitch, src_pitch, width)) {
      detail::copy_2d_kernel<std::uint32_t>(q, dst, dst_pitch, src, src_pitch, width, height);
    } else {
      q.ext_oneapi_memcpy2d(dst, dst_pitch, src, src_pitch, width, height);
    }
  });
}

inline StatusType memset_async(void* ptr, int value, std::size_t bytes, StreamType stream) {
  return detail::guard([&] { get_queue(stream).memset(ptr, value, bytes); });
}

// On Level Zero the free memory is only reported with ZES_ENABLE_SYSMAN=1
inline StatusType mem_get_info(std::size_t* free_bytes, std::size_t* total_bytes) {
  return detail::guard([&] {
    auto dev = default_queue().get_device();
    *total_bytes = dev.get_info<sycl::info::device::global_mem_size>();
    *free_bytes = dev.has(sycl::aspect::ext_intel_free_memory)
                      ? dev.get_info<sycl::ext::intel::info::device::free_memory>()
                      : *total_bytes;
  });
}

// ---- errors ----
inline const char* get_error_string(StatusType status) {
  return status == status::Success ? "success" : detail::last_error().c_str();
}
inline StatusType get_last_error() { return status::Success; }

}  // namespace runtime_api
}  // namespace gpu
