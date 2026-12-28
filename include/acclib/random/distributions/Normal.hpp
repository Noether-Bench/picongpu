
#pragma once

#include "acclib/random/engines/StubEngine.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace random
    {
        namespace distributions
        {
            namespace detail
            {
                template<typename T_Item, class T_PrngMethod, class T_ENABLER = void>
                class Normal;
            }

            template<typename T_Item, class T_PrngMethod = methods::StubRngMethod>
            struct Normal : public detail::Normal<T_Item, T_PrngMethod>
            {
                template<typename T_Engine>
                struct withRngMethod
                {
                    using type = Normal<T_Item, T_Engine>;
                };
            };

        }
    }
}

#include "acclib/random/distributions/normal/Gaussian_double.hpp"
#include "acclib/random/distributions/normal/Gaussian_float.hpp"
#include "acclib/random/distributions/normal/Gaussian_generic.hpp"
