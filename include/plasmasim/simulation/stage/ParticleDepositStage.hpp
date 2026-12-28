
#pragma once

#include <cstdint>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            struct ParticleDepositStage
            {
                void operator()(uint32_t const step) const;
            };

        }
    }
}
