
#pragma once

#include "acclib/particles/memory/frames/NullPage.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    class NullPage
    {
    public:
        enum
        {
            tileExtent = 0,
            dim = AXES3
        };
    };

}
