
#pragma once

#include "acclib/meta/RangePair.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_Item>
    struct IdentifierTag
    {
        using type = T_Item;
    };

    template<typename T_Item>
    struct IdentifierOf
    {
        using type = IdentifierTag<T_Item>;
    };

    template<typename T_Item>
    struct IdentifierOf<IdentifierTag<T_Item>>
    {
        using type = IdentifierTag<T_Item>;
    };

    template<typename T_Item>
    struct PointerEntry
    {
        using PointerToType = T_Item*;
        using type = acclib::meta::RangePair<typename IdentifierOf<T_Item>::type, PointerToType>;
    };

}
