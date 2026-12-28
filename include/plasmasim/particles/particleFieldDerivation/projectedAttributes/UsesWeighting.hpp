
#pragma once

#include <type_traits>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace projectedAttributes
            {
                template<typename T_DerivedQuantity>
                struct UsesWeighting : public std::false_type
                {
                };
            }
        }
    }
}
