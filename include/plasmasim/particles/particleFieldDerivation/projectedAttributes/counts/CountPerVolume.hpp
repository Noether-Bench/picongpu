
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/counts/CountPerVolume_iface.hpp"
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
                DEVICE_INLINE scalar_X CountPerVolume::operator()(T_ParticleRef& particle) const
                {
                    scalar_X const weighting = particle[weighting_];

                    scalar_X const countPerVolume
                        = weighting
                          / (static_cast<scalar_X>(sim.unit.nominalNumParticlesPerMacroParticle())
                             * sim.scaledUnits.getCellExtent().componentProduct());

                    return countPerVolume;
                }

                template<>
                struct UsesWeighting<CountPerVolume> : std::true_type
                {
                };
            }
        }
    }
}
