

#pragma once

#include "acclib/static_assert.hpp"

namespace acclib
{
    namespace traits
    {
        template<typename T_Wrapper, typename T_Key>
        struct TagPresence
        {
            ACCLIB_CASSERT_MSG_TYPE(
                ___HasIdentifier_is_not_specialized_for_T_Object,
                T_Wrapper,
                false && (sizeof(T_Wrapper) != 0));
        };

        template<typename T_Wrapper, typename T_Key>
        bool carriesIdentifier(T_Wrapper const& obj, T_Key const& key)
        {
            return TagPresence<T_Wrapper, T_Key>::type::value;
        }

    }

}
