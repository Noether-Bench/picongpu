
#pragma once

#include "acclib/random/distributions/uniform/Range.hpp"
#include "acclib/random/engines/StubEngine.hpp"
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
                template<typename T_Item, class T_PrngMethod, class T_ENABLER = void>
                class Uniform;

            }

            template<typename T_Item, class T_PrngMethod = methods::StubRngMethod>
            struct Uniform : public detail::Uniform<T_Item, T_PrngMethod>
            {
                template<typename T_Engine>
                struct withRngMethod
                {
                    using type = Uniform<T_Item, T_Engine>;
                };
            };

        }
    }
}

#include "acclib/random/distributions/uniform/FlatIntegral.hpp"
#include "acclib/random/distributions/uniform/FlatReal.hpp"
#include "acclib/random/distributions/uniform/Flat_generic.hpp"
