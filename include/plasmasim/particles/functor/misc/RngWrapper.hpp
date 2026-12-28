
#pragma once

#include <acclib/types.hpp>

#include <functional>

namespace plasmasim
{
    namespace particles
    {
        namespace functor
        {
            namespace misc
            {
                template<typename T_Executor, typename T_RandomGenerator>
                struct RngWrapper
                {
                    DEVICE_INLINE RngWrapper(
                        T_Executor const& worker,
                        T_RandomGenerator const& rng

                        )
                        : m_workerPtr(&worker)
                        , m_rng(rng)
                    {
                    }

                    DEVICE_INLINE
                    typename T_RandomGenerator::result_type operator()() const
                    {
                        return m_rng(*m_workerPtr);
                    }

                    T_Executor const* m_workerPtr;
                    mutable T_RandomGenerator m_rng;
                };

            }
        }
    }
}
