
#pragma once

#include "acclib/static_assert.hpp"
#include "acclib/types.hpp"

#if (ALPAKA_LANG_CUDA)
#    include <curand_kernel.h>
#elif (ALPAKA_LANG_HIP)
#    include <hiprand_kernel.h>
#else
#    include "acclib/random/engines/AcceleratorEngine.hpp"
#endif


namespace acclib
{
    namespace random
    {
        namespace methods
        {
#if (ALPAKA_ACC_GPU_CUDA_ENABLED || ALPAKA_ACC_GPU_HIP_ENABLED)
            template<typename T_Backend = acclib::Acc<AXES1>>
            class WeylXorMethod
            {
#    if (ALPAKA_LANG_HIP)
                using VendorStateType = hiprandStateXORWOW_t;
#    elif (ALPAKA_LANG_CUDA)
                using VendorStateType = curandStateXORWOW_t;
#    endif

            public:
                class TaskPhaseType
                {
                public:
                    ACCLIB_ALIGN(d, unsigned int);
                    ACCLIB_ALIGN(v[5], unsigned int);

                    HOST_DEVICE_INLINE TaskPhaseType()
                    {
                    }

                    DEVICE_INLINE TaskPhaseType(VendorStateType const& other)
                    {
#    if (ALPAKA_LANG_HIP)
                        auto nativeLayoutPtr
                            = reinterpret_cast<typename VendorStateType::native_layout_state const* const>(&other);
                        d = nativeLayoutPtr->d;
                        auto const* stateWordPtr = nativeLayoutPtr->x;
                        ACCLIB_STATIC_ASSERT_MSG(sizeof(v) == sizeof(nativeLayoutPtr->x), Size_mismatch);
#    elif (ALPAKA_LANG_CUDA)
                        d = other.d;
                        auto const* stateWordPtr = other.v;
                        ACCLIB_STATIC_ASSERT_MSG(sizeof(v) == sizeof(other.v), Size_mismatch);
#    endif
                        for(unsigned i = 0; i < sizeof(v) / sizeof(v[0]); i++)
                            v[i] = stateWordPtr[i];
                    }
                };

                template<typename T_Executor>
                DEVICE_INLINE void init(T_Executor const& worker, TaskPhaseType& state, uint32_t seed, uint32_t subsequence = 0)
                    const
                {
                    VendorStateType scratchState;

#    if (ALPAKA_ACC_GPU_HIP_ENABLED)
#        define ACCLIB_PRNG_INIT_FN hiprand_init
#    elif (ALPAKA_ACC_GPU_CUDA_ENABLED)
#        define ACCLIB_PRNG_INIT_FN curand_init
#    endif

                    ACCLIB_PRNG_INIT_FN(seed, subsequence, 0, &scratchState);

#    undef ACCLIB_PRNG_INIT_FN

                    state = scratchState;
                }

                template<typename T_Executor>
                DEVICE_INLINE uint32_t next32Bits(T_Executor const& worker, TaskPhaseType& state) const
                {
                    uint32_t const registerWord = advanceShiftRegister(state);
                    return registerWord + advanceCounter(state);
                }

                template<typename T_Executor>
                DEVICE_INLINE uint64_t next64Bits(T_Executor const& worker, TaskPhaseType& state) const
                {
                    uint64_t const highWord = next32Bits(worker, state);
                    uint64_t const lowWord = next32Bits(worker, state);
                    return (highWord << 32) ^ lowWord;
                }

                static std::string getName()
                {
                    return "WeylXorMethod";
                }

            private:
                DEVICE_INLINE static uint32_t advanceShiftRegister(TaskPhaseType& state)
                {
                    constexpr unsigned last = sizeof(TaskPhaseType::v) / sizeof(TaskPhaseType::v[0]) - 1u;
                    uint32_t const oldest = state.v[0] ^ (state.v[0] >> 2);
                    uint32_t const newest = state.v[last] ^ (state.v[last] << 4);
                    for(unsigned i = 0; i < last; i++)
                        state.v[i] = state.v[i + 1];
                    state.v[last] = newest ^ (oldest ^ (oldest << 1));
                    return state.v[last];
                }

                DEVICE_INLINE static uint32_t advanceCounter(TaskPhaseType& state)
                {
                    state.d += 362437;
                    return state.d;
                }
            };
#else
            template<typename T_Backend = acclib::Acc<AXES1>>
            using WeylXorMethod = AccEngineMethod<T_Backend>;
#endif
        }
    }
}
