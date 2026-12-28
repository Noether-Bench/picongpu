
#pragma once


#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        namespace boundary
        {
            template<typename T_ParticleGroup>
            inline void apply(T_ParticleGroup&& species, uint32_t currentStep);

        }
    }
}
