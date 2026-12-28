
#pragma once

#include "acclib/types.hpp"

#include <type_traits>

namespace acclib
{
    namespace traits
    {
        template<uint32_t T_workerLimit, typename T_Backend = Acc<AXES1>>
        struct WorkerCountOf
        {
            static constexpr uint32_t value = T_workerLimit;
        };

#if (ALPAKA_ACC_CPU_B_OMP2_T_SEQ_ENABLED)
        template<uint32_t T_workerLimit, typename... T_Args>
        struct WorkerCountOf<T_workerLimit, alpaka::AccCpuOmp2Blocks<T_Args...>>
        {
            static constexpr uint32_t value = 1u;
        };
#endif
#if (ALPAKA_ACC_CPU_B_SEQ_T_SEQ_ENABLED)
        template<uint32_t T_workerLimit, typename... T_Args>
        struct WorkerCountOf<T_workerLimit, alpaka::AccCpuSerial<T_Args...>>
        {
            static constexpr uint32_t value = 1u;
        };
#endif
#if (ALPAKA_ACC_CPU_B_TBB_T_SEQ_ENABLED)
        template<uint32_t T_workerLimit, typename... T_Args>
        struct WorkerCountOf<T_workerLimit, alpaka::AccCpuTbbBlocks<T_Args...>>
        {
            static constexpr uint32_t value = 1u;
        };
#endif
    }
}
