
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
            template<bool T_isLinear>
            struct AlgorithmTunnelRate
            {
                template<typename ElectricValueType, typename MagneticValueType, typename ParticleRef>
                HOST_DEVICE_INLINE IonizationResult
                operator()(MagneticValueType const bFieldScale, ElectricValueType const eFieldScale, ParticleRef& hostIon, scalar_X zeroOneSample)
                {
                    scalar_X const protonsPerAtom
                        = plasmasim::traits::AtomicNumberResolver<ParticleRef>::type::protonCount;
                    scalar_X const ionCharge = plasmasim::traits::attribute::ionLevelOf(hostIon);

                    if(ionCharge < protonsPerAtom)
                    {
                        uint32_t const cs = acclib::math::floor_to_int(ionCharge);
                        scalar_X const bindingEnergy =
                            typename plasmasim::traits::IonizationPotentialsTrait<ParticleRef>::type{}[cs];

                        scalar_X const atomicField = sim.scaledUnits.conv().eFieldToHartreeField(acclib::math::euclideanNorm(eFieldScale));
                        scalar_X const tunnelProb
                            = ratePerAtomicTime(atomicField, ionCharge + scalar_X(1.0), bindingEnergy) * stepInAtomicTime();

                        if(zeroOneSample < tunnelProb)
                        {
                            return IonizationResult{bindingEnergy, 1u};
                        }
                    }
                    return IonizationResult{0.0, 0u};
                }

            private:
                HOST_DEVICE_INLINE static auto stepInAtomicTime()
                {
                    return sim.scaledUnits.conv().timeToHartreeTime(sim.scaledUnits.getStepSize());
                }

                HOST_DEVICE_INLINE static scalar_X ratePerAtomicTime(
                    scalar_X const atomicField,
                    scalar_X const chargePlusOne,
                    scalar_X const bindingEnergy)
                {
                    constexpr scalar_X pi = acclib::math::Pi<scalar_X>::value;
                    scalar_X const quantumNum = chargePlusOne / math::sqrt(scalar_X(2.0) * bindingEnergy);
                    scalar_X const chargeCubed = ionMath::cube(chargePlusOne);
                    scalar_X const scaledFieldTerm = scalar_X(3.0) * ionMath::cube(quantumNum) * atomicField;

                    scalar_X const powerBase
                        = scalar_X(4.0) * math::exp(1._X) * chargeCubed / (atomicField * ionMath::fourthPow(quantumNum));
                    scalar_X const tunnelPrefactor = math::pow(powerBase, quantumNum);

                    scalar_X const quasiStaticRate = atomicField * ionMath::square(tunnelPrefactor) / (scalar_X(8.0) * pi * chargePlusOne)
                                                     * math::exp(scalar_X(-2.0) * chargeCubed / scaledFieldTerm);

                    if constexpr(T_isLinear)
                    {
                        return quasiStaticRate * math::sqrt(scaledFieldTerm / (pi * chargeCubed));
                    }
                    return quasiStaticRate;
                }
            };

        }
    }
}
