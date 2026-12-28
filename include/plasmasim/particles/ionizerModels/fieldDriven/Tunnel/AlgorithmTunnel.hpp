
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/IonizationResult.hpp"
#include "plasmasim/particles/ionizerModels/utilities.hpp"
#include "plasmasim/particles/traits/AtomicNumberResolver.hpp"
#include "plasmasim/particles/traits/IonizationPotentialsTrait.hpp"
#include "plasmasim/traits/attribute/IonLevelTrait.hpp"

#include <acclib/algorithms/math/Constants.hpp>
#include <acclib/algorithms/math/precision/FloatingPointQueries.hpp>
#include <acclib/types.hpp>



namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            struct AlgorithmTunnel
            {
                template<typename ElectricValueType, typename MagneticValueType, typename ParticleRef>
                HOST_DEVICE_INLINE IonizationResult
                operator()(MagneticValueType const bFieldScale, ElectricValueType const eFieldScale, ParticleRef& hostIon, scalar_X zeroOneSample)
                {
                    scalar_X const protonsPerAtom
                        = plasmasim::traits::AtomicNumberResolver<ParticleRef>::type::protonCount;
                    scalar_X ionCharge = plasmasim::traits::attribute::ionLevelOf(hostIon);

                    if(ionCharge < protonsPerAtom)
                    {
                        uint32_t const cs = acclib::math::floor_to_int(ionCharge);
                        scalar_X const bindingEnergy =
                            typename plasmasim::traits::IonizationPotentialsTrait<ParticleRef>::type{}[cs];

                        constexpr scalar_X pi = acclib::math::Pi<scalar_X>::value;
                        scalar_X atomicField = sim.scaledUnits.conv().eFieldToHartreeField(acclib::math::euclideanNorm(eFieldScale));

                        scalar_X const ratePrefactorDivisor = 2.3784142300054;

                        scalar_X const tunnelExponent = math::sqrt(ionMath::cube(scalar_X(2.) * bindingEnergy)) / atomicField;

                        scalar_X photonAssistedRate = math::sqrt(scalar_X(6.) * pi) / ratePrefactorDivisor * bindingEnergy
                                              * math::sqrt(scalar_X(1.) / tunnelExponent)
                                              * math::exp(-scalar_X(2. / 3.) * tunnelExponent);

                        auto const atomicTimeStep = sim.scaledUnits.conv().timeToHartreeTime(sim.scaledUnits.getStepSize());
                        scalar_X const ionizationProbability = photonAssistedRate * atomicTimeStep;

                        if(zeroOneSample < ionizationProbability)
                        {
                            return IonizationResult{bindingEnergy, 1u};
                        }
                    }
                    return IonizationResult{0.0, 0u};
                }
            };

        }
    }
}
