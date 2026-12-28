
#pragma once

#include "acclib/kernel/warp.hpp"
#include "acclib/memory/Array.hpp"
#include "acclib/types.hpp"

#include <alpaka/intrinsic/Traits.hpp>
#include <alpaka/warp/Traits.hpp>

#include <climits>
#include <type_traits>

namespace acclib
{
    namespace kernel
    {
        namespace detail
        {
            template<typename T_Item, bool T_hasFastAtomic>
            struct ConcurrentIncrement
            {
                template<typename T_Backend, typename T_ExecLevel>
                HOST_DEVICE_INLINE T_Item operator()(T_Backend const& acc, T_Item* ptr, T_ExecLevel const& hierarchy)
                {
                    return ::alpaka::atomicOp<::alpaka::AtomicAdd>(acc, ptr, T_Item(1), hierarchy);
                }
            };

#if ACCLIB_DEVICE_COMPILE == 1 && (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
            template<typename T>
            struct ConcurrentIncrementNativeCheck
            {
                static inline constexpr bool value
                    = std::is_same_v<T, int> || std::is_same_v<T, unsigned int> || std::is_same_v<T, long long int>
                      || std::is_same_v<T, unsigned long long int> || std::is_same_v<T, float>;
            };

            template<typename T_Item, bool T_UseNative = ConcurrentIncrementNativeCheck<T_Item>::value>
            struct ConcurrentIncrementNative : public ConcurrentIncrement<T_Item, false>
            {
            };

            template<typename T_Item>
            struct ConcurrentIncrementNative<T_Item, true>
            {
                template<typename T_Backend, typename T_ExecLevel>
                HOST_DEVICE_INLINE T_Item operator()(T_Backend const& acc, T_Item* ptr, T_ExecLevel const& hierarchy)
                {
                    auto const mask = alpaka::warp::activemask(acc);
                    auto const laneLeader = alpaka::ffs(acc, static_cast<std::make_signed_t<decltype(mask)>>(mask)) - 1;

                    auto result = T_Item{};
                    int const laneId = readLaneIndex();
                    if(laneId == laneLeader)
                        result = ::alpaka::atomicOp<::alpaka::AtomicAdd>(
                            acc,
                            ptr,
                            static_cast<T_Item>(alpaka::popcount(acc, mask)),
                            hierarchy);
                    result = laneBroadcast(mask, result, laneLeader);
                    return result
                           + static_cast<T_Item>(
                               alpaka::popcount(acc, mask & ((static_cast<decltype(mask)>(1u) << laneId) - 1u)));
                }
            };

            template<>
            struct ConcurrentIncrementNative<long long int, true>
            {
                template<typename T_Backend, typename T_ExecLevel>
                HOST_DEVICE_INLINE long long int operator()(
                    T_Backend const& acc,
                    long long int* ptr,
                    T_ExecLevel const&,
                    T_ExecLevel const& hierarchy)
                {
                    return static_cast<long long int>(ConcurrentIncrementNative<unsigned long long int>()(
                        acc,
                        reinterpret_cast<unsigned long long int*>(ptr),
                        hierarchy));
                }
            };

            template<typename T_Item>
            struct ConcurrentIncrement<T_Item, true> : public ConcurrentIncrementNative<T_Item>
            {
            };
#endif

        }

        template<typename T, typename T_Executor, typename T_ExecLevel>
        HOST_DEVICE_INLINE T concurrentIncrement(T_Executor const& worker, T* ptr, T_ExecLevel const& hierarchy)
        {
            return detail::ConcurrentIncrement<T, (ACCLIB_CUDA_ARCH >= 300 || ALPAKA_COMP_HIP)>()(
                worker.getAccelerator(),
                ptr,
                hierarchy);
        }

        template<typename T>
        HOST_DEVICE_INLINE T concurrentIncrement(T* ptr)
        {
            acclib::memory::Array<std::byte, sizeof(acclib::Acc<AXES1>)> placeholderAcc(std::byte(0));
            return detail::ConcurrentIncrement<T, (ACCLIB_CUDA_ARCH >= 300 || ALPAKA_COMP_HIP)>()(
                *reinterpret_cast<acclib::Acc<AXES1>*>(placeholderAcc.data()),
                ptr,
                ::alpaka::hierarchy::Grids());
        }

        template<typename T_Item, typename T_Executor, typename T_ExecLevel>
        DEVICE_INLINE void concurrentExchange(
            T_Executor const& worker,
            T_Item* ptr,
            T_Item const value,
            T_ExecLevel const& hierarchy)
        {
#if ACCLIB_DEVICE_COMPILE == 1 && (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
            const auto mask = alpaka::warp::activemask(worker.getAccelerator());
            auto const laneLeader
                = alpaka::ffs(worker.getAccelerator(), static_cast<std::make_signed_t<decltype(mask)>>(mask)) - 1;
            if(readLaneIndex() == laneLeader)
#endif
                ::alpaka::atomicOp<::alpaka::AtomicExch>(worker.getAccelerator(), ptr, value, hierarchy);
        }
    }
}
