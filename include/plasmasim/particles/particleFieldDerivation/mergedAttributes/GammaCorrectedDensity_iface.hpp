
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/ChainedQuantity.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/energetics/EnergyPerVolume_iface.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace mergedAttributes
            {
                template<typename T_ParticleGroup>
                struct GammaCorrectedDensityOperationImpl;

                struct GammaCorrectedDensityOperation
                {
                    template<typename T_ParticleGroup>
                    struct apply
                    {
                        using type = GammaCorrectedDensityOperationImpl<T_ParticleGroup>;
                    };
                };

                struct GammaCorrectedDensityDescription;

                using GammaCorrectedDensity = ChainedDeriveQuantity<
                    particleFieldDerivation::projectedAttributes::CountPerVolume,
                    particleFieldDerivation::projectedAttributes::EnergyPerVolume,
                    GammaCorrectedDensityOperation,
                    GammaCorrectedDensityDescription>;
            }
        }
    }
}
