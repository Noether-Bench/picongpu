
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim::particles::placement::detail
{
    struct RealToMacroSplit
    {
        HOST_DEVICE_INLINE uint32_t
        operator()(scalar_X const expectedPartsPerCell, uint32_t macroCount, scalar_X& weighting) const;
    };

}
