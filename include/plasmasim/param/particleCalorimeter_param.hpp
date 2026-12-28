
#pragma once

#include <acclib/attribute/FunctionQualifiers.hpp>

namespace plasmasim
{
    namespace angleDetector
    {
        HOST_DEVICE_INLINE vec2_X
        yawPitchToUnitCoords(scalar_X const yaw, scalar_X const pitch, scalar_X const yawLimit, scalar_X const pitchLimit)
        {
            return vec2_X(0.5_X + 0.5_X * yaw / yawLimit, 0.5_X + 0.5_X * pitch / pitchLimit);
        }

    }
}
