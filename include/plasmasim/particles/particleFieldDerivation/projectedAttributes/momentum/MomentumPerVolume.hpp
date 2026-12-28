
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/UsesWeighting.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/momentum/MomentumPerVolume_iface.hpp"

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
                DEVICE_INLINE scalar_X MomentumPerVolume<T_axisIdx>::operator()(T_ParticleRef& particle) const
                {
                    constexpr scalar_X RECIPROCAL_CELL_VOLUME = scalar_X(1.0) / sim.scaledUnits.getCellExtent().componentProduct();
                    return particle[momentum_][T_axisIdx] * RECIPROCAL_CELL_VOLUME;
                }

                template<size_t T_axisIdx>
                struct UsesWeighting<MomentumPerVolume<T_axisIdx>> : std::true_type
                {
                };

            }
        }
    }
}
