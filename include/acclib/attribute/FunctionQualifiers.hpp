
#pragma once

#include <alpaka/alpaka.hpp>


#define HOST_DEVICE_INLINE ALPAKA_FN_HOST_ACC ALPAKA_FN_INLINE
#define DEVICE_INLINE ALPAKA_FN_ACC ALPAKA_FN_INLINE
#define DEVICE_ONLY_FN ALPAKA_FN_ACC
#define HOST_INLINE ALPAKA_FN_HOST ALPAKA_FN_INLINE

#ifndef __CUDA_ARCH__
#    define ACCLIB_CUDA_ARCH 0
#else
#    define ACCLIB_CUDA_ARCH __CUDA_ARCH__
#endif

#define ACCLIB_GLOBAL_KEYWORD DEVICE_INLINE

#if defined(__CUDACC__)
#    define ACCLIB_NO_NVCC_HDWARNING _Pragma("hd_warning_disable")
#else
#    define ACCLIB_NO_NVCC_HDWARNING
#endif
