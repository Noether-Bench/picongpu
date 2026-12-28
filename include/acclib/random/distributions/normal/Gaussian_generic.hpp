
#pragma once

#include "acclib/random/distributions/Normal.hpp"
#include "acclib/types.hpp"

#include <type_traits>

namespace acclib
{
    namespace random
    {
        namespace distributions
        {
            namespace detail
            {
                template<typename T_Item, typename T_PrngMethod>
                class Normal<T_Item, T_PrngMethod, void>
                {
                    using PrngMethod = T_PrngMethod;
                    using TaskPhaseType = typename PrngMethod::TaskPhaseType;

                public:
                    using result_type = T_Item;

                    template<typename T_Executor>
                    DEVICE_INLINE result_type operator()(T_Executor const& worker, TaskPhaseType& state)
                    {
                        return ::alpaka::rand::distribution::createNormalReal<T_Item>(worker.getAccelerator())(state);
                    }
                };

            }
        }
    }
}
