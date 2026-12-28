
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/ChainedQuantity.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/counts/CountPerVolume_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/momentum/WeightedVelocityComponent_iface.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace mergedAttributes
            {
                struct MeanNormalizeOperation
                {
                    template<typename T_ParticleGroup>
                    struct apply
                    {
                        using type = MeanNormalizeOperation;
                    };

                    template<typename T_Executor>
                    HOST_DEVICE_INLINE void operator()(T_Executor const& worker, vec1_X& dst, vec1_X const& accumulatedDensity) const;
                };

                template<typename T_DerivedQuantity>
                struct MeanQuantityDescription;

                template<typename T_DerivedQuantity>
                using MeanQuantity = ChainedDeriveQuantity<
                    T_DerivedQuantity,
                    particleFieldDerivation::projectedAttributes::CountPerVolume,
                    MeanNormalizeOperation,
                    MeanQuantityDescription<T_DerivedQuantity>>;

                template<size_t T_axisIdx>
                using MeanVelocity
                    = MeanQuantity<particleFieldDerivation::projectedAttributes::WeightedVelocityComponent<T_axisIdx>>;
            }
        }
    }
}
