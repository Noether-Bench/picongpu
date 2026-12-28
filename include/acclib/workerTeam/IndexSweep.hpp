
#pragma once

#include "acclib/workerTeam/Config.hpp"
#include "acclib/workerTeam/Idx.hpp"
#include "acclib/workerTeam/Variable.hpp"
#include "acclib/workerTeam/Worker.hpp"
#include "acclib/types.hpp"

#include <cstdint>
#include <type_traits>
#include <utility>

namespace acclib
{
    namespace workerTeam
    {
        namespace detail
        {
            struct FunctorInvokerWithLaneVars
            {
                template<typename T_Callable, typename... T_LaneVars>
                HOST_DEVICE_INLINE auto operator()(T_Callable&& functor, Idx idx, T_LaneVars&&... laneVars) const
                    -> decltype(std::forward<T_Callable>(functor)(idx, std::forward<T_LaneVars>(laneVars)...))
                {
                    return std::forward<T_Callable>(functor)(idx, std::forward<T_LaneVars>(laneVars)...);
                }

                template<typename T_Callable, typename... T_LaneVars>
                HOST_DEVICE_INLINE auto operator()(T_Callable&& functor, Idx idx, T_LaneVars&&... laneVars) const
                    -> decltype(std::forward<T_Callable>(functor)(std::forward<T_LaneVars>(laneVars)...))
                {
                    return std::forward<T_Callable>(functor)(std::forward<T_LaneVars>(laneVars)...);
                }
            };

            struct FunctorInvokerWithoutLaneVars
            {
                template<typename T_Callable>
                HOST_DEVICE_INLINE auto operator()(T_Callable&& functor, Idx idx) const
                    -> decltype(std::forward<T_Callable>(functor)(idx))
                {
                    return std::forward<T_Callable>(functor)(idx);
                }

                template<typename T_Callable>
                HOST_DEVICE_INLINE auto operator()(T_Callable&& functor, Idx idx) const
                    -> decltype(std::forward<T_Callable>(functor)())
                {
                    return std::forward<T_Callable>(functor)();
                }
            };

            struct FunctorInvoker
            {
                template<typename T_Callable, typename... T_LaneVars>
                requires(sizeof...(T_LaneVars) != 0)
                HOST_DEVICE_INLINE decltype(auto) operator()(T_Callable&& functor, Idx idx, T_LaneVars&&... laneVars) const
                {
                    return FunctorInvokerWithLaneVars{}(
                        std::forward<T_Callable>(functor),
                        idx,
                        std::forward<T_LaneVars>(laneVars)[idx]...);
                }

                template<typename T_Callable, typename... T_LaneVars>
                requires(sizeof...(T_LaneVars) == 0)
                HOST_DEVICE_INLINE decltype(auto) operator()(T_Callable&& functor, Idx idx, T_LaneVars&&...) const
                {
                    return FunctorInvokerWithoutLaneVars{}(std::forward<T_Callable>(functor), idx);
                }
            };
        }

        template<typename T_Executor, typename T_Config>
        class IndexSweep;

        template<typename T_Executor, uint32_t T_itemCount, uint32_t T_vectorWidth>
        class IndexSweep<T_Executor, Config<T_itemCount, T_Executor::numWorkers(), T_vectorWidth>>
            : Config<T_itemCount, T_Executor::numWorkers(), T_vectorWidth>
            , T_Executor
        {
            template<typename T_Callable, typename... T_LaneVars>
            static constexpr bool returnsVoid
                = std::is_void_v<std::invoke_result_t<detail::FunctorInvoker, T_Callable, Idx, T_LaneVars...>>;

        public:
            using BaseLayout = Config<T_itemCount, T_Executor::numWorkers(), T_vectorWidth>;

            using BaseLayout::itemCount;
            using BaseLayout::numWorkers;
            using BaseLayout::vectorWidth;

            HOST_DEVICE_INLINE
            IndexSweep(T_Executor const& worker) : T_Executor(worker)
            {
            }

            HOST_DEVICE_INLINE auto acquireWorker() const
            {
                return static_cast<T_Executor>(*this);
            }


            template<typename T_Callable, typename... T_LaneVars>
            requires(returnsVoid<T_Callable, T_LaneVars...> && itemCount != 1)
            HOST_DEVICE_INLINE void operator()(T_Callable&& functor, T_LaneVars&&... laneVars) const
            {
                constexpr uint32_t fullRounds = itemCount / (vectorWidth * numWorkers);
                if constexpr(fullRounds != 0u)
                {
                    for(uint32_t i = 0u; i < fullRounds; ++i)
                    {
                        uint32_t const workerStart = i * vectorWidth;
                        uint32_t const firstIdx = workerStart * numWorkers + vectorWidth * this->workerOrdinal();
                        for(uint32_t s = 0u; s < vectorWidth; ++s)
                            detail::FunctorInvoker{}(functor, Idx(firstIdx + s, workerStart + s), laneVars...);
                    }
                }

                constexpr bool hasTailIndices = (itemCount % (vectorWidth * numWorkers)) != 0u;
                if constexpr(hasTailIndices)
                {
                    constexpr uint32_t tailIndexCount = itemCount - (fullRounds * numWorkers * vectorWidth);
                    for(uint32_t s = 0u; s < vectorWidth; ++s)
                    {
                        if(this->workerOrdinal() * vectorWidth + s < tailIndexCount)
                        {
                            constexpr uint32_t workerStart = fullRounds * vectorWidth;
                            uint32_t const firstIdx = workerStart * numWorkers + vectorWidth * this->workerOrdinal();
                            detail::FunctorInvoker{}(functor, Idx(firstIdx + s, workerStart + s), laneVars...);
                        }
                    }
                }
            }

            template<typename T_Callable, typename... T_LaneVars>
            requires(returnsVoid<T_Callable, T_LaneVars...> && itemCount == 1)
            HOST_DEVICE_INLINE void operator()(T_Callable&& functor, T_LaneVars&&... laneVars) const
            {
                if(this->workerOrdinal() == 0u)
                    detail::FunctorInvoker{}(
                        std::forward<T_Callable>(functor),
                        Idx(0u, 0u),
                        std::forward<T_LaneVars>(laneVars)...);
            }

            template<typename T_Callable, typename... T_LaneVars>
            requires(!returnsVoid<T_Callable, T_LaneVars...>)
            HOST_DEVICE_INLINE auto operator()(T_Callable&& functor, T_LaneVars&&... laneVars) const
            {
                using ResultType = std::invoke_result_t<detail::FunctorInvoker, T_Callable&, Idx, T_LaneVars&...>;
                auto tmp = makeWorkerVar<std::decay_t<ResultType>>(*this);

                this->operator()(
                    [&](Idx const idx)
                    {
                        tmp[idx] = detail::FunctorInvoker{}(
                            std::forward<T_Callable>(functor),
                            idx,
                            std::forward<T_LaneVars>(laneVars)...);
                    });
                return tmp;
            }

        };

        namespace traits
        {
            template<typename T_Executor, uint32_t T_itemCount, uint32_t T_vectorWidth = 1u>
            struct MakeIndexSweep
            {
                using type = IndexSweep<T_Executor, Config<T_itemCount, T_Executor::numWorkers(), T_vectorWidth>>;
            };

            template<typename T_Executor, uint32_t T_itemCount, uint32_t T_vectorWidth = 1u>
            using MakeIndexSweep_t = typename MakeIndexSweep<T_Executor, T_itemCount, T_vectorWidth>::type;
        }


        template<typename T_Executor>
        HOST_DEVICE_INLINE auto makeIndexSweep(T_Executor const& worker)
        {
            return traits::MakeIndexSweep_t<T_Executor, T_Executor::blockDomainSize()>(worker);
        }

        template<uint32_t T_itemCount, typename T_Executor>
        HOST_DEVICE_INLINE auto makeIndexSweep(T_Executor const& worker)
        {
            return traits::MakeIndexSweep_t<T_Executor, T_itemCount>(worker);
        }

        template<uint32_t T_itemCount, uint32_t T_vectorWidth, typename T_Executor>
        HOST_DEVICE_INLINE auto makeIndexSweep(T_Executor const& worker)
        {
            return traits::MakeIndexSweep_t<T_Executor, T_itemCount, T_vectorWidth>(worker);
        }


        template<typename T_Executor>
        HOST_DEVICE_INLINE auto makeLeader(T_Executor const& worker)
        {
            return makeIndexSweep<1, 1>(worker);
        }

    }
}
