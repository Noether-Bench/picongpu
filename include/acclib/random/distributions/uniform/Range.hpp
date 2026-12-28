
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    namespace random
    {
        namespace distributions
        {
            namespace uniform
            {
                template<typename T_Item>
                struct ExcludeLowerBound
                {
                };

                template<typename T_Item>
                struct ExcludeUpperBound
                {
                    struct Reduced
                    {
                    };

                    struct Repeat
                    {
                    };

                    struct UpperMapsToZero
                    {
                    };
                };

            }
        }
    }
}
