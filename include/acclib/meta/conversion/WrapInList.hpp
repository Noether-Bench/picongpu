
#pragma once

#include "acclib/meta/MetaListLib.hpp"

namespace acclib
{
    namespace detail
    {
        template<typename T_Item>
        struct WrapInList
        {
            using type = mp_list<T_Item>;
        };

        template<typename... Ts>
        struct WrapInList<mp_list<Ts...>>
        {
            using type = mp_list<Ts...>;
        };
    }

    template<typename T_Item>
    using WrapInList = typename detail::WrapInList<T_Item>::type;
}
