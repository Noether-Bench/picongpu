
#pragma once

#include "acclib/random/distributions/Uniform.hpp"
#include "acclib/random/distributions/uniform/Range.hpp"
#include "acclib/random/distributions/uniform/FlatReal.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace random
    {
        namespace distributions
        {
            namespace detail
            {
                template<typename T_Item, class T_PrngMethod>
                class Uniform<T_Item, T_PrngMethod, std::enable_if_t<std::is_floating_point_v<T_Item>>>
                    : public distributions::Uniform<typename uniform::ExcludeUpperBound<T_Item>::Reduced, T_PrngMethod>
                {
                };

                template<typename T_Item, class T_PrngMethod>
                class Uniform<
                    uniform::ExcludeUpperBound<T_Item>,
                    T_PrngMethod,
                    std::enable_if_t<std::is_floating_point_v<T_Item>>>
                    : public distributions::Uniform<typename uniform::ExcludeUpperBound<T_Item>::Reduced, T_PrngMethod>
                {
                };
            }
        }
    }
}
