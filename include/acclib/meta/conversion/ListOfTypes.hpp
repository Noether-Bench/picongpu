

#pragma once

#include "acclib/meta/MetaListLib.hpp"

namespace acclib
{
    template<typename... T_Args>
    using MakeList_t = mp_flatten<mp_list<T_Args...>>;
}
