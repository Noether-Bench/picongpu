
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/UsesWeighting.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/momentum/MomentumComponent_iface.hpp"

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
                DEVICE_INLINE scalar_X MomentumAlongAxis<T_axisIdx>::operator()(T_ParticleRef& particle) const
                {
                    return particle[momentum_][T_axisIdx];
                }

                template<size_t T_axisIdx>
                struct UsesWeighting<MomentumAlongAxis<T_axisIdx>> : std::true_type
                {
                };

            }
        }
    }
}
