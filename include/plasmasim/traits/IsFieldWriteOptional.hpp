
#pragma once

#include <type_traits>

namespace plasmasim
{
    namespace traits
    {
        template<typename T_GridQuantity>
        struct IsFieldWriteOptional : std::false_type
        {
        };

    }
}
