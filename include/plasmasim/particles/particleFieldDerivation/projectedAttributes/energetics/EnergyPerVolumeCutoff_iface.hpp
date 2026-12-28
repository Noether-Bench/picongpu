
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/energetics/EnergyPerVolume_iface.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#include "plasmasim/traits/BaseUnitIndex.hpp"

#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/CarriesIdentifiers.hpp>

#include <vector>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace projectedAttributes
            {
                template<typename T_ParamHolder>
                struct EnergyPerVolumeCutoff : public EnergyPerVolume
                {
                    HOST_INLINE static std::string getName()
                    {
                        return "energyDensityCutoff";
                    }

                    template<class T_ParticleRef>
                    DEVICE_INLINE scalar_X operator()(T_ParticleRef& particle) const;
                };
            }
        }

        namespace traits
        {
            template<typename T_ParticleGroup, typename T_ParamHolder>
            struct SpeciesSuitableForSolver<
                T_ParticleGroup,
                particleFieldDerivation::projectedAttributes::EnergyPerVolumeCutoff<T_ParamHolder>>
                : public SpeciesSuitableForSolver<T_ParticleGroup, particleFieldDerivation::projectedAttributes::EnergyPerVolume>
            {
            };
        }
    }
}
