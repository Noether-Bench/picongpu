
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_TypeListSrc, typename T_TypeListToDrop>
    struct DropFromList
    {
        template<typename T_Value>
        using isMarkedToDrop = boost::mp11::mp_contains<T_TypeListToDrop, T_Value>;

        using type = mp_remove_if<T_TypeListSrc, isMarkedToDrop>;
    };

}
