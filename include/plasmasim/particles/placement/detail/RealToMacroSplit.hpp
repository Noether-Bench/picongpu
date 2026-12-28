
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/particles/placement/detail/RealToMacroSplit_iface.hpp"

namespace plasmasim::particles::placement::detail
{
    HOST_DEVICE_INLINE uint32_t RealToMacroSplit::operator()(
        scalar_X const expectedPartsPerCell,
        uint32_t macroCount,
        scalar_X& weighting) const
    {
        ACCLIB_CASSERT_MSG(__MIN_WEIGHTING_must_be_greater_than_zero, MIN_MACRO_WEIGHT > scalar_X(0.0));
        weighting = scalar_X(0.0);
        scalar_X const maxPtclPerCell = expectedPartsPerCell / MIN_MACRO_WEIGHT;
        macroCount = acclib::math::floor_to_int(math::min(scalar_X(macroCount), maxPtclPerCell));
        if(macroCount > 0u)
            weighting = expectedPartsPerCell / scalar_X(macroCount);

        return macroCount;
    }
}
