
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/energetics/EnergyPerVolume_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/energetics/ParticleEnergy.hpp"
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
                DEVICE_INLINE scalar_X EnergyPerVolume::operator()(T_ParticleRef& particle) const
                {
                    scalar_X const kineticEnergy = ParticleEnergy{}(particle);
                    return kineticEnergy * reciprocalCellVolume;
                }

                template<>
                struct UsesWeighting<EnergyPerVolume> : std::true_type
                {
                };
            }
        }
    }
}
