
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/boundary/Kind.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        namespace boundary
        {
            struct Description
            {
                Kind kind = Kind::Sink;

                uint32_t offset = 0u;

                scalar_X temperature = 0.0_X;
            };

        }
    }
}
