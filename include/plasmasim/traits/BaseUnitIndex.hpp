
#pragma once

#include <cstdint>

namespace plasmasim
{
    constexpr uint32_t BaseUnitCount = 7;

    namespace BaseUnitIndex
    {
        enum BaseUnitKind_t
        {
            length = 0,
            mass = 1,
            time = 2,
            ampereIndex = 3,
            thermalTemperature = 4,
            substanceAmount = 5,
            photometricIntensity = 6,
        };
    }

}
