
#pragma once

#include <acclib/attribute/FunctionQualifiers.hpp>

namespace plasmasim::spaceMomentum
{
    template<typename T_LowerType, typename T_UpperType>
    struct RangePair
    {
        T_LowerType first;
        T_UpperType second;

        HOST_DEVICE_INLINE RangePair(T_LowerType inLower, T_UpperType inUpper) : first{inLower}, second{inUpper}
        {
        }

        RangePair() = default;

        RangePair(RangePair const&) = default;
    };
}
