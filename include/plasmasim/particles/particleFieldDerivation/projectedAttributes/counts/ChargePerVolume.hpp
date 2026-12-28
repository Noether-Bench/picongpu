
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/counts/ChargePerVolume_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/UsesWeighting.hpp"
#include "plasmasim/traits/attribute/ChargeTrait.hpp"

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
                DEVICE_INLINE scalar_X ChargePerVolume::operator()(T_ParticleRef& particle) const
                {
                    scalar_X const weighting = particle[weighting_];
                    scalar_X const charge = plasmasim::traits::attribute::weightedCharge(weighting, particle);

                    scalar_X const cellChargeDensity = charge / sim.scaledUnits.getCellExtent().componentProduct();

                    return cellChargeDensity;
                }

                template<>
                struct UsesWeighting<ChargePerVolume> : std::true_type
                {
                };
            }
        }
    }
}
