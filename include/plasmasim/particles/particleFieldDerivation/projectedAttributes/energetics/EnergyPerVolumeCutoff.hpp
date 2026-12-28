
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/energetics/EnergyPerVolumeCutoff_iface.hpp"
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
                template<class T_ParamHolder>
                template<class T_ParticleRef>
                DEVICE_INLINE scalar_X EnergyPerVolumeCutoff<T_ParamHolder>::operator()(T_ParticleRef& particle) const
                {
                    using ParamBase = T_ParamHolder;

                    scalar_X const maxEnergyLimit = ParamBase::maxEnergyLimit;
                    auto const cutoffEnergyPerWeighting = maxEnergyLimit / sim.unit.energyScale();

                    scalar_X const weighting = particle[weighting_];
                    scalar_X const kineticEnergy = ParticleEnergy{}(particle);
                    scalar_X const cutoffEnergy = cutoffEnergyPerWeighting * weighting;

                    return kineticEnergy < cutoffEnergy ? kineticEnergy * reciprocalCellVolume : scalar_X(0.);
                }

                template<typename T_ParamHolder>
                struct UsesWeighting<EnergyPerVolumeCutoff<T_ParamHolder>> : std::true_type
                {
                };
            }
        }
    }
}
