

#pragma once

#include "acclib/static_assert.hpp"

#include <climits>
#include <type_traits>

namespace acclib
{
    template<typename T>
    T bitReverse(T value)
    {
        ACCLIB_STATIC_ASSERT_MSG(
            std::is_integral_v<T> && std::is_unsigned_v<T>,
            Unsigned_integers_required, );
        T result = value;
        int s = sizeof(T) * CHAR_BIT - 1;
        for(value >>= 1; value; value >>= 1)
        {
            result <<= 1;
            result |= value & 1;
            s--;
        }
        result <<= s;
        return result;
    }

}
