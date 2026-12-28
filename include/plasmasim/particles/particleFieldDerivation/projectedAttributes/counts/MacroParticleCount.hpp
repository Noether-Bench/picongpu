
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/UsesWeighting.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/counts/MacroParticleCount_iface.hpp"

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
                DEVICE_INLINE scalar_X MacroParticleCount::operator()(T_ParticleRef& particle) const
                {
                    return 1.0;
                }

                template<>
                struct UsesWeighting<MacroParticleCount> : std::false_type
                {
                };
            }
        }
    }
}
