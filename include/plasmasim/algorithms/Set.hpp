
#pragma once

#include <acclib/types.hpp>

namespace plasmasim
{
    using namespace acclib;

    template<typename Value_>
    struct Set
    {
        HOST_DEVICE_INLINE Set(Value_ defaultValue) : value(defaultValue)
        {
        }

        template<typename Dst, typename T_Executor>
        HOST_DEVICE_INLINE void operator()(T_Executor const&, Dst& dst) const
        {
            dst = value;
        }

    private:
        ACCLIB_ALIGN(value, Value_ const);
    };
}
