
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    using namespace acclib;

#if (!ALPAKA_LANG_CUDA && !ALPAKA_COMP_HIP)
    struct DeviceMemoryPool
    {
        using AllocatorHandle = int;

        int getAllocatorHandle()
        {
            return 0;
        }
    };
#endif
}
