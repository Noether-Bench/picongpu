
#pragma once

#include "MetaListLib.hpp"

namespace acclib
{
    template<typename... Lists>
    using ListCrossProduct = mp_product<mp_list, Lists...>;
}
