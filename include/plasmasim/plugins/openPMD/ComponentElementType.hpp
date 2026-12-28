
#pragma once

#include <acclib/traits/ComponentElementType.hpp>

#include <type_traits>

namespace acclib
{
    namespace traits
    {
        template<>
        struct ComponentElementType<bool>
        {
            using type = std::enable_if_t<sizeof(bool) == sizeof(char), char>;
        };

    }
}
