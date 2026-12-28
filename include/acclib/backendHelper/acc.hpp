
#pragma once

#include <alpaka/alpaka.hpp>

#include <cstdint>

namespace acclib
{
    using IdxType = uint32_t;
    using BufferIndexType = size_t;

    template<uint32_t T_spaceDim>
    using DimensionTag = ::alpaka::DimInt<T_spaceDim>;
    using CpuDevice = ::alpaka::DevCpu;

#if (ALPAKA_ACC_GPU_CUDA_ENABLED)
    using AcceleratorDevice = ::alpaka::DevCudaRt;
    template<uint32_t T_spaceDim>
    using Acc = ::alpaka::AccGpuCudaRt<DimensionTag<T_spaceDim>, IdxType>;
#elif (ALPAKA_ACC_GPU_HIP_ENABLED)
    using AcceleratorDevice = ::alpaka::DevHipRt;
    template<uint32_t T_spaceDim>
    using Acc = ::alpaka::AccGpuHipRt<DimensionTag<T_spaceDim>, IdxType>;
#elif (                                                                                                               \
    ALPAKA_ACC_CPU_B_SEQ_T_OMP2_ENABLED || ALPAKA_ACC_CPU_B_SEQ_T_THREADS_ENABLED                                     \
    || ALPAKA_ACC_CPU_B_OMP2_T_SEQ_ENABLED || ALPAKA_ACC_CPU_B_SEQ_T_SEQ_ENABLED                                      \
    || ALPAKA_ACC_CPU_B_TBB_T_SEQ_ENABLED)

    using AcceleratorDevice = ::alpaka::DevCpu;

#    if (ALPAKA_ACC_CPU_B_SEQ_T_OMP2_ENABLED)
    template<uint32_t T_spaceDim>
    using Acc = ::alpaka::AccCpuOmp2Threads<DimensionTag<T_spaceDim>, IdxType>;
#    endif

#    if (ALPAKA_ACC_CPU_B_OMP2_T_SEQ_ENABLED)
    template<uint32_t T_spaceDim>
    using Acc = ::alpaka::AccCpuOmp2Blocks<DimensionTag<T_spaceDim>, IdxType>;
#    endif

#    if (ALPAKA_ACC_CPU_B_SEQ_T_THREADS_ENABLED)
    template<uint32_t T_spaceDim>
    using Acc = ::alpaka::AccCpuThreads<DimensionTag<T_spaceDim>, IdxType>;
#    endif

#    if (ALPAKA_ACC_CPU_B_SEQ_T_SEQ_ENABLED)
    template<uint32_t T_spaceDim>
    using Acc = ::alpaka::AccCpuSerial<DimensionTag<T_spaceDim>, IdxType>;
#    endif

#    if (ALPAKA_ACC_CPU_B_TBB_T_SEQ_ENABLED)
    template<uint32_t T_spaceDim>
    using Acc = ::alpaka::AccCpuTbbBlocks<DimensionTag<T_spaceDim>, IdxType>;
#    endif
#endif

#if (ACCLIB_USE_ASYNC_QUEUES == 1)
    using AcceleratorDeviceQueue = ::alpaka::Queue<AcceleratorDevice, ::alpaka::NonBlocking>;
#else
    using AcceleratorDeviceQueue = ::alpaka::Queue<AcceleratorDevice, ::alpaka::Blocking>;
#endif

    using AcceleratorDeviceEvent = alpaka::Event<AcceleratorDeviceQueue>;

#if defined(__CUDA_ARCH__) || (defined(__HIP_DEVICE_COMPILE__) && __HIP_DEVICE_COMPILE__ == 1 && defined(__HIP__))
#    define ACCLIB_DEVICE_COMPILE 1
#else
#    define ACCLIB_DEVICE_COMPILE 0
#endif

}
