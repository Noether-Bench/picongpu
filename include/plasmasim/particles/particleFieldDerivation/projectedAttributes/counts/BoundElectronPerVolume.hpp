
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/counts/BoundElectronPerVolume_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/counts/ChargePerVolume_iface.hpp"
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
                DEVICE_INLINE scalar_X BoundElectronPerVolume::operator()(T_ParticleRef& particle) const
                {
                    scalar_X const weighting = particle[weighting_];
                    scalar_X const heldElectrons = particle[heldElectrons_];

                    scalar_X const boundElectronPerVolume
                        = weighting * heldElectrons
                          / (static_cast<scalar_X>(sim.unit.nominalNumParticlesPerMacroParticle())
                             * sim.scaledUnits.getCellExtent().componentProduct());

                    return boundElectronPerVolume;
                }

                template<>
                struct UsesWeighting<BoundElectronPerVolume> : std::true_type
                {
                };
            }
        }
    }
}
