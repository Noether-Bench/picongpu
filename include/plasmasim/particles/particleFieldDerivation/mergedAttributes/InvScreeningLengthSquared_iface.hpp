
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/ChainedQuantity.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/counts/ChargePerVolume_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/energetics/EnergyPerVolume_iface.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace mergedAttributes
            {
                struct InvScreeningLengthSquaredOperation
                {
                    template<typename T_ParticleGroup>
                    struct apply
                    {
                        using type = InvScreeningLengthSquaredOperation;
                    };

                    template<typename T_Backend>
                    HOST_DEVICE_INLINE void operator()(T_Backend const& acc, vec1_X& chargePerCellVolume, vec1_X const& cellEnergy)
                        const;
                };
                struct InvScreeningLengthSquaredDescription;

                using InvScreeningLengthSquared = ChainedDeriveQuantity<
                    particleFieldDerivation::projectedAttributes::ChargePerVolume,
                    particleFieldDerivation::projectedAttributes::EnergyPerVolume,
                    InvScreeningLengthSquaredOperation,
                    InvScreeningLengthSquaredDescription>;
            }
        }
    }
}
