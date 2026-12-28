
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/mergedAttributes/MeanQuantity_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/mergedAttributes/GammaCorrectedDensity_iface.hpp"
#include "plasmasim/traits/frame/MassAccessor.hpp"

#include <limits>
#include <string>
#include <vector>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace mergedAttributes
            {
                template<typename T_ParticleGroup>
                struct GammaCorrectedDensityOperationImpl
                {
                    template<typename T_Executor>
                    HOST_DEVICE_INLINE void operator()(T_Executor const& worker, vec1_X& speciesDensity, vec1_X const& cellEnergy)
                        const
                    {
                        scalar_X const densityCodeUnits
                            = speciesDensity[0] * static_cast<scalar_X>(sim.unit.nominalNumParticlesPerMacroParticle());
                        if(densityCodeUnits > std::numeric_limits<scalar_X>::min())
                        {
                            scalar_X const meanEnergy = cellEnergy[0] / densityCodeUnits;
                            scalar_X const speciesRestMass
                                = plasmasim::traits::frame::particleMassOf<typename T_ParticleGroup::PageType>();
                            scalar_X const meanGamma
                                = meanEnergy
                                      / (speciesRestMass * sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity())
                                  + 1.0_X;
                            scalar_X const invMeanGammaSquared = 1.0_X / meanGamma / meanGamma;
                            speciesDensity *= invMeanGammaSquared;
                        }
                    }
                };

                struct GammaCorrectedDensityDescription
                {
                    HOST_DEVICE_INLINE vec1_64 getSiUnit() const
                    {
                        return projectedAttributes::CountPerVolume().getSiUnit();
                    }

                    HOST_INLINE std::vector<scalar_64> getSiDimension() const
                    {
                        return projectedAttributes::CountPerVolume().getSiDimension();
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return "relativisticDensity";
                    }
                };

            }
        }
    }
}
