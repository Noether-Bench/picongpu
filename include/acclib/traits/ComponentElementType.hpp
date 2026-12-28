
#pragma once

#include <cstdint>
#include <type_traits>

namespace acclib
{
    namespace traits
    {
        template<typename T_Item, bool T_IsBuiltin = std::is_fundamental<T_Item>::value>
        struct ComponentElementType;

        template<typename T_Item>
        struct ComponentElementType<T_Item, true>
        {
            using type = T_Item;
        };

    }

}
