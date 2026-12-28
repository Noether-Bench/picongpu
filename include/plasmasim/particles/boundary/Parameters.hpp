
#pragma once

#include "plasmasim/defines.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        namespace boundary
        {
            struct Parameters
            {
                uint32_t axis;

                int32_t interiorLowerBound;

                int32_t interiorUpperBound;
            };
        }
    }
}
