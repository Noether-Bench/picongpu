
#pragma once

#include "plasmasim/algorithms/MomentumVelocity.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/UsesWeighting.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/momentum/MomentumComponent_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/momentum/WeightedVelocityComponent_iface.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <type_traits>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace projectedAttributes
            {
                template<size_t T_axisIdx>
                template<typename T_ParticleRef>
                DEVICE_INLINE scalar_X WeightedVelocityComponent<T_axisIdx>::operator()(T_ParticleRef& particle) const
                {
                    scalar_X const weighting = particle[weighting_];
                    scalar_X const mass = plasmasim::traits::attribute::particleMassOf(weighting, particle);

                    return weighting * (plasmasim::MomentumVelocity{}(particle[momentum_], mass))[T_axisIdx];
                }

                template<size_t T_axisIdx>
                struct UsesWeighting<WeightedVelocityComponent<T_axisIdx>> : std::true_type
                {
                };

            }
        }
    }
}
