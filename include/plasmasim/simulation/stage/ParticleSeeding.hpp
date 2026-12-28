
#pragma once

#include <cstdint>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            struct ParticleSeeding
            {
                void operator()(uint32_t const step) const;
            };
        }
    }
}
