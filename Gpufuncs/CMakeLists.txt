if(RMG_CUDA_ENABLED)
# This is necessary in order to work around a cmake bug
# in version prior to 3.10 where quotes around string
# literals are escaped in a way that causes nvcc to fail.

# Work around CMake quote-escaping on -DBUILD_DATE
remove_definitions(-DBUILD_DATE="${BuildDate}")

set(CUDA_PROPAGATE_HOST_FLAGS OFF)

if(NOT GPU_TARGET)
    set(GPU_TARGET "sm_80")
endif()

set(NV_SM "")
set(NV_COMP "")

if(${GPU_TARGET} MATCHES sm_70)
    if(NOT MIN_ARCH)
        set(MIN_ARCH 700)
    endif()
    set(NV_SM "${NV_SM} -gencode arch=compute_70,code=sm_70")
    set(NV_COMP "-gencode arch=compute_70,code=compute_70")
    message(STATUS "    compile for CUDA arch 7.0 (Volta)")
endif()

if(${GPU_TARGET} MATCHES sm_80)
    if(NOT MIN_ARCH)
        set(MIN_ARCH 800)
    endif()
    set(NV_SM "${NV_SM} -gencode arch=compute_80,code=sm_80")
    set(NV_COMP "-gencode arch=compute_80,code=compute_80")
    message(STATUS "    compile for CUDA arch 8.0 (Ampere A100)")
endif()

if(${GPU_TARGET} MATCHES sm_86)
    if(NOT MIN_ARCH)
        set(MIN_ARCH 860)
    endif()
    set(NV_SM "${NV_SM} -gencode arch=compute_86,code=sm_86")
    set(NV_COMP "-gencode arch=compute_86,code=compute_86")
    message(STATUS "    compile for CUDA arch 8.6 (Ampere RTX/A40)")
endif()

if(${GPU_TARGET} MATCHES sm_89)
    if(NOT MIN_ARCH)
        set(MIN_ARCH 890)
    endif()
    set(NV_SM "${NV_SM} -gencode arch=compute_89,code=sm_89")
    set(NV_COMP "-gencode arch=compute_89,code=compute_89")
    message(STATUS "    compile for CUDA arch 8.9 (Ada Lovelace)")
endif()

if(${GPU_TARGET} MATCHES sm_90)
    if(NOT MIN_ARCH)
        set(MIN_ARCH 900)
    endif()
    set(NV_SM "${NV_SM} -gencode arch=compute_90,code=sm_90")
    set(NV_COMP "-gencode arch=compute_90,code=compute_90")
    message(STATUS "    compile for CUDA arch 9.0 (Hopper H100/H200)")
endif()

if(${GPU_TARGET} MATCHES sm_100)
    if(NOT MIN_ARCH)
        set(MIN_ARCH 1000)
    endif()
    set(NV_SM "${NV_SM} -gencode arch=compute_100,code=sm_100")
    set(NV_COMP "-gencode arch=compute_100,code=compute_100")
    message(STATUS "    compile for CUDA arch 10.0 (Blackwell B100/B200/GB200)")
endif()

if(${GPU_TARGET} MATCHES sm_120)
    if(NOT MIN_ARCH)
        set(MIN_ARCH 1200)
    endif()
    set(NV_SM "${NV_SM} -gencode arch=compute_120,code=sm_120")
    set(NV_COMP "-gencode arch=compute_120,code=compute_120")
    message(STATUS "    compile for CUDA arch 12.0 (Blackwell RTX 50-series)")
endif()

if(NOT MIN_ARCH)
    message(FATAL_ERROR "GPU_TARGET must contain a valid sm_XX (e.g. sm_70, sm_80, sm_86, sm_89, sm_90, sm_100, sm_120)")
endif()

if(CMAKE_BUILD_TYPE STREQUAL "Release")
    set(CUDA_NVCC_FLAGS_RELEASE "${CUDA_NVCC_FLAGS_RELEASE} ${NV_SM} ${NV_COMP} -std=c++20 -DCUDA_API_PER_THREAD_DEFAULT_STREAM=1 --expt-relaxed-constexpr --extended-lambda")
elseif(CMAKE_BUILD_TYPE STREQUAL "DEBUG")
    set(CUDA_NVCC_FLAGS_DEBUG "${CUDA_NVCC_FLAGS_DEBUG} ${NV_SM} ${NV_COMP} -std=c++20 -DCUDA_API_PER_THREAD_DEFAULT_STREAM=1 --expt-relaxed-constexpr --extended-lambda")
endif()

set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} ${NV_SM} ${NV_COMP} -std=c++20 --expt-relaxed-constexpr --extended-lambda -I$(MPICH_DIR)/include" CACHE STRING "NVCC flags" FORCE)

if(MPI_CXX_INCLUDE_DIRS)
    include_directories(${MPI_CXX_INCLUDE_DIRS})
endif()

add_definitions( "-DMIN_CUDA_ARCH=${MIN_ARCH}" )
set(LIB_TYPE STATIC)
  add_library(Gpufuncs ${LIB_TYPE}
  ${PROJECT_SOURCE_DIR}/Gpufuncs/app8_del2_gpu.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/GpuNegate.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/gramsch_update_psi_gpu.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/GpuEleMul.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/ExxGpuGamma.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/ExxGpuKpoint.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/GpuProductBr.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/prolong_orthorhombic.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/prolong_hex.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/GpuFill.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/GpuVxc_x_psi_noncoll.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/GpuRhomatrixConvert.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/GpuCommuteMatrix.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/gpu_solver_bridge.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/GetNewRhoGpu.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/ProlongGpuBatch.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/gpu_conversions.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/gpu_psi_gather.cu
  ${PROJECT_SOURCE_DIR}/Gpufuncs/GpuTiledM_transpose.cu)

endif(RMG_CUDA_ENABLED)

if(RMG_HIP_ENABLED)
set(MY_HIPCC_OPTIONS "-fPIE -ffast-math -std=c++20")
if(NOT "${MPI_CXX_COMPILER_INCLUDE_DIRS}" STREQUAL "")
    include_directories("${MPI_CXX_COMPILER_INCLUDE_DIRS}")
endif()
if(CRAY_HOST)
    include_directories("$(MPICH_DIR)/include")
endif()

# All sources are .cu files shared with the CUDA build (one source for both backends),
# except gputranspose.hip.cpp, which has no CUDA counterpart.
set(GPUFUNCS_HIP_SOURCES
    GpuProductBr.cu
    GpuEleMul.cu
    ExxGpuGamma.cu
    ExxGpuKpoint.cu
    GpuFill.cu
    GpuNegate.cu
    gramsch_update_psi_gpu.cu
    app8_del2_gpu.cu
    prolong_orthorhombic.cu
    prolong_hex.cu
    gputranspose.hip.cpp
    GpuVxc_x_psi_noncoll.cu
    GpuRhomatrixConvert.cu
    GpuCommuteMatrix.cu
    GpuTiledM_transpose.cu
    gpu_psi_gather.cu
    gpu_solver_bridge.cu
    gpu_conversions.cu
    GetNewRhoGpu.cu
    ProlongGpuBatch.cu)

set_source_files_properties(${GPUFUNCS_HIP_SOURCES} PROPERTIES HIP_SOURCE_PROPERTY_FORMAT 1)

hip_add_library(Gpufuncs
    ${GPUFUNCS_HIP_SOURCES}
    HIPCC_OPTIONS ${MY_HIPCC_OPTIONS})
include_directories("${RMG_SOURCE_DIR}/Headers/")
endif(RMG_HIP_ENABLED)




# SYCL builds compile the HIP/CUDA sources of the GPU multigrid solver, the GPU density and the GPU
# exact exchange as SYCL C++ (gpu_sycl_runtime.h maps the kernel launches and the gpu* runtime calls).
if(RMG_SYCL_ENABLED)
set(GPUFUNCS_SYCL_SOURCES
    ${PROJECT_SOURCE_DIR}/Gpufuncs/gpu_solver_bridge.cu
    ${PROJECT_SOURCE_DIR}/Gpufuncs/ProlongGpuBatch.cu
    ${PROJECT_SOURCE_DIR}/Gpufuncs/GetNewRhoGpu.cu
    ${PROJECT_SOURCE_DIR}/Gpufuncs/ExxGpuKpoint.cu
    ${PROJECT_SOURCE_DIR}/Gpufuncs/ExxGpuGamma.cu)
set_source_files_properties(${GPUFUNCS_SYCL_SOURCES} PROPERTIES LANGUAGE CXX COMPILE_OPTIONS "-xc++")
add_library(Gpufuncs STATIC ${GPUFUNCS_SYCL_SOURCES})
target_include_directories(Gpufuncs PRIVATE "${RMG_SOURCE_DIR}/Headers/" "${PROJECT_SOURCE_DIR}/RMG/Headers/")
endif(RMG_SYCL_ENABLED)
