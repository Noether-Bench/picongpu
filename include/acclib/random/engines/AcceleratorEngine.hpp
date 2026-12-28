
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    namespace random
    {
        namespace methods
        {
            template<typename T_Backend = acclib::Acc<AXES1>>
            class AccEngineMethod
            {
            public:
                using TaskPhaseType = decltype(::alpaka::rand::engine::createDefault(
                    alpaka::core::declval<T_Backend const&>(),
                    alpaka::core::declval<uint32_t&>(),
                    alpaka::core::declval<uint32_t&>()));

                template<typename T_Executor>
                DEVICE_INLINE void init(T_Executor const& worker, TaskPhaseType& state, uint32_t seed, uint32_t subsequence = 0)
                    const
                {
                    state = ::alpaka::rand::engine::createDefault(worker.getAccelerator(), seed, subsequence);
                }

                template<typename T_Executor>
                DEVICE_INLINE uint32_t next32Bits(T_Executor const& worker, TaskPhaseType& state) const
                {
                    return ::alpaka::rand::distribution::createUniformUint<uint32_t>(worker.getAccelerator())(state);
                }

                template<typename T_Executor>
                DEVICE_INLINE uint64_t next64Bits(T_Executor const& worker, TaskPhaseType& state) const
                {
                    uint64_t result = next32Bits(worker, state);
                    result <<= 32;
                    result ^= next32Bits(worker, state);
                    return result;
                }

                static std::string getName()
                {
                    return "AccEngineMethod";
                }
            };

        }
    }
}
