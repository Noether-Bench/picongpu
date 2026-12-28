
#pragma once

namespace acclib
{
    namespace type
    {
        enum RegionKind
        {
            INNER = 1u,
            OUTER = 2u,
            GHOST_REGION = 4u
        };

    }

    using namespace type;
}
