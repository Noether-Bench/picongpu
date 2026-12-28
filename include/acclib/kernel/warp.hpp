
#pragma once

#include <alpaka/warp/Traits.hpp>

#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)

#    include "acclib/types.hpp"

namespace acclib
{
    namespace kernel
    {
#    if (__CUDA_ARCH__ >= 130)
        DEVICE_INLINE uint32_t readLaneIndex()
        {
            uint32_t id;
            asm("mov.u32 %0, %%laneid;" : "=r"(id));
            return id;
        }
#    elif ALPAKA_COMP_HIP
        DEVICE_INLINE uint32_t readLaneIndex()
        {
            return __lane_id();
        }
#    endif


#    if (__CUDA_ARCH__ >= 300 || ALPAKA_COMP_HIP)

        template<typename T_LaneMask, typename T_PayloadType>
        DEVICE_INLINE T_PayloadType laneBroadcast(T_LaneMask const mask, T_PayloadType const data, int const sourceLane);

        template<typename T, typename... T_CandidateList>
        inline constexpr bool isAnyOfTypes(std::tuple<T_CandidateList...>)
        {
            return std::disjunction_v<std::is_same<T, T_CandidateList>...>;
        }

        template<typename T_LaneMask, typename T_PayloadType, typename T_EnableCheck = void>
        struct LaneBroadcastImpl
        {
            DEVICE_INLINE T_PayloadType operator()(T_LaneMask const mask, T_PayloadType data, int const sourceLane) const
            {
                static_assert(sizeof(T_PayloadType) >= sizeof(int) && (sizeof(T_PayloadType) % sizeof(int)) == 0);
                int* const pData = reinterpret_cast<int*>(&data);
                for(int i = 0; i < sizeof(T_PayloadType) / sizeof(int); ++i)
                    pData[i] = laneBroadcast(mask, pData[i], sourceLane);

                return data;
            }
        };

        using ShuffleSupportedTypes = std::tuple<
            int,
            unsigned,
            float
#        if (!ALPAKA_COMP_CLANG_CUDA)
            ,
            double,
            unsigned long,
            unsigned long long,
            long,
            long long
#        endif
            >;

        template<typename T_LaneMask, typename T_PayloadType>
        struct LaneBroadcastImpl<
            T_LaneMask,
            T_PayloadType,
            std::enable_if_t<isAnyOfTypes<T_PayloadType>(ShuffleSupportedTypes{})>>
        {
            DEVICE_INLINE T_PayloadType operator()(T_LaneMask const mask, T_PayloadType const data, int const sourceLane) const
            {
#        if (ALPAKA_COMP_HIP)
                return __shfl(data, sourceLane);
#        else
                return __shfl_sync(mask, data, sourceLane);
#        endif
            }
        };

        template<typename T_LaneMask, typename T_PayloadType>
        DEVICE_INLINE T_PayloadType laneBroadcast(T_LaneMask const mask, T_PayloadType const data, int const sourceLane)
        {
            return LaneBroadcastImpl<T_LaneMask, T_PayloadType>{}(mask, data, sourceLane);
        }
#    endif

    }
}

#endif
