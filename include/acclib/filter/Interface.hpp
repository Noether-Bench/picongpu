
#pragma once

#include "acclib/functor/Interface.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace filter
    {
        template<typename T_UserCallable, uint32_t T_argCount>
        using Interface = acclib::functor::Interface<T_UserCallable, T_argCount, bool>;

    }
}
