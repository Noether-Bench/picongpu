
#pragma once


#include <type_traits>

namespace plasmasim
{
    namespace traits
    {
        template<typename T_GridQuantity>
        struct IsFieldLimitedToDomain : std::true_type
        {
        };

    }
}
