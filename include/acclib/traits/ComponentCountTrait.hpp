
#pragma once

#include "acclib/static_assert.hpp"

#include <cstdint>
#include <type_traits>

namespace acclib
{
    namespace traits
    {
        template<typename T_Item, bool T_IsBuiltin = std::is_fundamental_v<T_Item>>
        struct ComponentCountTrait
        {
            ACCLIB_CASSERT_MSG_TYPE(
                __GetNComponents_is_not_defined_for_this_type,
                T_Item,
                false && (sizeof(T_Item) != 0));
            static constexpr uint32_t value = 0;
        };

        template<typename T_Item>
        struct ComponentCountTrait<T_Item, true>
        {
            static constexpr uint32_t value = 1;
        };

    }

}
