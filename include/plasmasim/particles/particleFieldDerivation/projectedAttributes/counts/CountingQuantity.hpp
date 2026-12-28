
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/counts/ParticleCount_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/UsesWeighting.hpp"

#include <type_traits>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace projectedAttributes
            {
                template<class T_ParticleRef>
                DEVICE_INLINE scalar_X Counter::operator()(T_ParticleRef& particle) const
                {
                    scalar_X const weighting = particle[weighting_];

                    scalar_X const normalizedWeighting
                        = weighting / static_cast<scalar_X>(sim.unit.nominalNumParticlesPerMacroParticle());

                    return normalizedWeighting;
                }

                template<>
                struct UsesWeighting<Counter> : std::true_type
                {
                };
            }
        }
    }
}
