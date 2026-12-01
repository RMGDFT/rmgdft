#pragma once

#if HIP_ENABLED || CUDA_ENABLED

    #if HIP_ENABLED
        #include <hip/hip_runtime.h>
    #endif

    #ifndef HIP_DEVICE
    #define HIP_DEVICE __attribute__((device))
    #endif

    #ifndef HIP_GLOBAL                       
    #define HIP_GLOBAL __attribute__((global))
    #endif

    #ifndef HIP_RESTRICT
    #define HIP_RESTRICT __restrict__
    #endif
#endif

