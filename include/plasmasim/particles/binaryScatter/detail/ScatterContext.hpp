
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace binaryScatter
        {
            namespace detail
            {
                template<typename T_Executor, typename T_RandomHandle>
                struct ScatterContext
                {
                    T_Executor const* m_workerPtr;
                    mutable T_RandomHandle* m_hRandom;

                    DEVICE_INLINE ScatterContext(T_Executor const& worker, T_RandomHandle& hRandom)
                        : m_workerPtr(&worker)
                        , m_hRandom(&hRandom)
                    {
                    }
                };

                template<typename T_Executor, typename T_RandomHandle>
                DEVICE_INLINE auto makeScatterContext(T_Executor const& worker, T_RandomHandle& hRandom)
                {
                    return ScatterContext<T_Executor, T_RandomHandle>(worker, hRandom);
                }

            }
        }
    }
}
