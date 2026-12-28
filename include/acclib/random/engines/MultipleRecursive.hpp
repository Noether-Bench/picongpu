
#pragma once

#include "acclib/static_assert.hpp"
#include "acclib/types.hpp"

#if (!ALPAKA_ACC_GPU_CUDA_ENABLED)
#    include "acclib/random/engines/AcceleratorEngine.hpp"
#else
#    include <curand_kernel.h>
#endif


namespace acclib
{
    namespace random
    {
        namespace methods
        {
#if (!ALPAKA_ACC_GPU_CUDA_ENABLED)
            template<typename T_Backend = acclib::Acc<AXES1>>
            using MultipleRecursiveMethod = AccEngineMethod<T_Backend>;
#else
            template<typename T_Backend = acclib::Acc<AXES1>>
            class MultipleRecursiveMethod
            {
            public:
                struct TaskPhaseType
                {
                    double s1[3];
                    double s2[3];
                };

                template<typename T_Executor>
                DEVICE_INLINE void init(T_Executor const& worker, TaskPhaseType& state, uint32_t seed, uint32_t subsequence = 0)
                    const
                {
                    curandStateMRG32k3a scratchState;
                    curand_init(seed, subsequence, 0, &scratchState);
                    adoptNativeState(state, scratchState);
                }

                template<typename T_Executor>
                DEVICE_INLINE uint32_t next32Bits(T_Executor const& worker, TaskPhaseType& state) const
                {
                    return curand(reinterpret_cast<curandStateMRG32k3a*>(&state));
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
                    return "MultipleRecursiveMethod";
                }

            private:
                ACCLIB_STATIC_ASSERT_MSG(sizeof(TaskPhaseType::s1) == sizeof(curandStateMRG32k3a::s1), Size_mismatch);
                ACCLIB_STATIC_ASSERT_MSG(sizeof(TaskPhaseType::s2) == sizeof(curandStateMRG32k3a::s2), Size_mismatch);
                ACCLIB_STATIC_ASSERT_MSG(
                    offsetof(TaskPhaseType, s1) == offsetof(curandStateMRG32k3a, s1)
                        && offsetof(TaskPhaseType, s2) == offsetof(curandStateMRG32k3a, s2),
                    Layout_mismatch);

                DEVICE_INLINE static void adoptNativeState(TaskPhaseType& dest, curandStateMRG32k3a const& src)
                {
                    dest = reinterpret_cast<TaskPhaseType const&>(src);
                }
            };
#endif
        }
    }
}
