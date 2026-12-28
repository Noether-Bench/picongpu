
#pragma once

#include <acclib/meta/String.hpp>

namespace acclib
{
    namespace traits
    {
        template<typename T_Item>
        struct StaticNameOf
        {
            using type = acclib::meta::String<>;
        };

        template<typename T_Item>
        using NameStringOf_t = typename StaticNameOf<T_Item>::type;

    }
}
