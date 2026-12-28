
#pragma once

#include "plasmasim/algorithms/LorentzFactor.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/UsesWeighting.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/energetics/RadiatedPower_iface.hpp"
#include "plasmasim/traits/attribute/ChargeTrait.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/static_assert.hpp>

#include <type_traits>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace projectedAttributes
            {
                template<class T_ParticleRef>
                DEVICE_INLINE scalar_X RadiatedPower::operator()(T_ParticleRef& particle) const
                {
                    constexpr bool hasPreviousMomentum
                        = acclib::traits::TagPresence<typename T_ParticleRef::PageType, momentumPrevious>::type::value;
                    ACCLIB_CASSERT_MSG_TYPE(
                        species_must_have_previous_momentum_identifier,
                        T_ParticleRef,
                        hasPreviousMomentum);

                    vec3_X const mom = particle[momentum_];
                    vec3_X const prevMomentum = particle[momentumPrevious_];
                    scalar_X const weighting = particle[weighting_];
                    scalar_X const charge = plasmasim::traits::attribute::weightedCharge(weighting, particle);
                    scalar_X const mass = plasmasim::traits::attribute::particleMassOf(weighting, particle);

                    LorentzFactor<scalar_X> calcLorentzFactor;
                    typename LorentzFactor<scalar_X>::scalarType const gamma = calcLorentzFactor(mom, mass);
                    scalar_X const gammaSquared = gamma * gamma;
                    scalar_X const c2 = sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity();

                    vec3_X const momentumRate = (mom - prevMomentum) / scalar_X(sim.scaledUnits.getStepSize());
                    scalar_X const radiationFactor
                        = charge * charge
                          / (scalar_X(6.0) * PI * sim.scaledUnits.getPermittivity() * c2 * sim.scaledUnits.getLightVelocity() * mass * mass)
                          * gammaSquared * gammaSquared;
                    scalar_X const momentumToBetaScale = scalar_X(1.0) / (mass * sim.scaledUnits.getLightVelocity() * gamma);
                    scalar_X const radiatedPower = radiationFactor
                                                * (acclib::math::euclideanNormSq(momentumRate)
                                                   - momentumToBetaScale * momentumToBetaScale
                                                         * acclib::math::euclideanNormSq(acclib::math::cross(mom, momentumRate)));

                    return radiatedPower;
                }

                template<>
                struct UsesWeighting<RadiatedPower> : std::true_type
                {
                };
            }
        }
    }
}
