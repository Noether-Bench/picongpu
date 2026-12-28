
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
            template<Kind T_boundaryKind>
            struct ApplyImpl
            {
                template<typename T_ParticleGroup>
                void operator()(T_ParticleGroup& species, uint32_t exchangeMode, uint32_t currentStep)
                {
                }
            };

            template<Kind T_boundaryKind, typename T_ParticleGroup>
            inline void dispatchBoundary(T_ParticleGroup& species, uint32_t exchangeMode, uint32_t currentStep)
            {
                ApplyImpl<T_boundaryKind>{}(species, exchangeMode, currentStep);
            }

        }
    }
}
