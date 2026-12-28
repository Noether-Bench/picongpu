
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/IonizationResult.hpp"
#include "plasmasim/particles/traits/AtomicNumberResolver.hpp"
#include "plasmasim/particles/traits/IonizationPotentialsTrait.hpp"
#include "plasmasim/particles/traits/ScreenedChargeTrait.hpp"
#include "plasmasim/traits/attribute/IonLevelTrait.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            struct AlgorithmBarrierSuppression
            {
                template<typename ElectricValueType, typename ParticleRef>
                HOST_DEVICE_INLINE IonizationResult operator()(ElectricValueType const eFieldScale, ParticleRef& hostIon)
                {
                    scalar_X const protonsPerAtom
                        = plasmasim::traits::AtomicNumberResolver<ParticleRef>::type::protonCount;
                    scalar_X const ionCharge = plasmasim::traits::attribute::ionLevelOf(hostIon);

                    if(ionCharge < protonsPerAtom)
                    {
                        uint32_t const cs = acclib::math::floor_to_int(ionCharge);
                        scalar_X const bindingEnergy =
                            typename plasmasim::traits::IonizationPotentialsTrait<ParticleRef>::type{}[cs];
                        scalar_X const chargePlusOne = ionCharge + scalar_X(1.0);
                        scalar_X const suppressionField = bindingEnergy * bindingEnergy / (scalar_X(4.0) * chargePlusOne);
                        if(sim.scaledUnits.conv().eFieldToHartreeField(acclib::math::euclideanNorm(eFieldScale)) >= suppressionField)
                        {
                            return IonizationResult{bindingEnergy, 1u};
                        }
                    }
                    return IonizationResult{0.0, 0u};
                }
            };

        }
    }

    namespace particles
    {
        namespace ionizerModels
        {
            struct AlgorithmBarrierSuppressionScreened
            {
                template<typename ElectricValueType, typename ParticleRef>
                HOST_DEVICE_INLINE IonizationResult operator()(ElectricValueType const eFieldScale, ParticleRef& hostIon)
                {
                    scalar_X const protonsPerAtom
                        = plasmasim::traits::AtomicNumberResolver<ParticleRef>::type::protonCount;
                    scalar_X ionCharge = plasmasim::traits::attribute::ionLevelOf(hostIon);

                    if(ionCharge < protonsPerAtom)
                    {
                        uint32_t cs = acclib::math::floor_to_int(ionCharge);
                        scalar_X const bindingEnergy =
                            typename plasmasim::traits::IonizationPotentialsTrait<ParticleRef>::type{}[cs];
                        scalar_X const screenedCharge =
                            typename plasmasim::traits::ScreenedChargeTrait<ParticleRef>::type{}[cs];
                        scalar_X suppressionField = bindingEnergy * bindingEnergy / (scalar_X(4.0) * screenedCharge);

                        if(sim.scaledUnits.conv().eFieldToHartreeField(acclib::math::euclideanNorm(eFieldScale)) >= suppressionField)
                        {
                            return IonizationResult{bindingEnergy, 1u};
                        }
                    }
                    return IonizationResult{0.0, 0u};
                }
            };

        }
    }

    namespace particles
    {
        namespace ionizerModels
        {
            struct AlgorithmBarrierStarkShifted
            {
                template<typename ElectricValueType, typename ParticleRef>
                HOST_DEVICE_INLINE IonizationResult operator()(ElectricValueType const eFieldScale, ParticleRef& hostIon)
                {
                    scalar_X const protonsPerAtom
                        = plasmasim::traits::AtomicNumberResolver<ParticleRef>::type::protonCount;
                    scalar_X ionCharge = plasmasim::traits::attribute::ionLevelOf(hostIon);

                    if(ionCharge < protonsPerAtom)
                    {
                        uint32_t cs = acclib::math::floor_to_int(ionCharge);
                        scalar_X const bindingEnergy =
                            typename plasmasim::traits::IonizationPotentialsTrait<ParticleRef>::type{}[cs];
                        scalar_X suppressionField
                            = (math::sqrt(scalar_X(2.)) - scalar_X(1.)) * math::pow(bindingEnergy, scalar_X(3. / 2.));

                        if(sim.scaledUnits.conv().eFieldToHartreeField(acclib::math::euclideanNorm(eFieldScale)) >= suppressionField)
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
