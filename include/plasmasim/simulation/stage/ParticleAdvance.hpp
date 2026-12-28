
#pragma once

#include <acclib/eventHub/Manager.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            struct ParticleAdvance
            {
                void operator()(uint32_t const step, acclib::JobTicket& transferEvent) const;
            };

        }
    }
}
