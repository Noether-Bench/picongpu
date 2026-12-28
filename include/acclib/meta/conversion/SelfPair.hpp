
#pragma once

#include "acclib/meta/RangePair.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_Item>
    struct SelfPair
    {
        using type = acclib::meta::RangePair<T_Item, T_Item>;
    };


}
