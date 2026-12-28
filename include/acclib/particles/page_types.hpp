
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    using exchangeIndex_t = unsigned int;
#define INVALID_INDEX (exchangeIndex_t(0xFFFF'FFFF))

    using cellLocalId_t = uint16_t;
#define INVALID_LOCAL_INDEX (cellLocalId_t(0xFFFF))

    enum PageType
    {
        CORE_PAGE = 0u,
        BORDER_PAGE = 1u,
        BIG_PAGE = 2u
    };
}
