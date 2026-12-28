
#pragma once

#include "plasmasim/algorithms/LorentzFactor.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/UsesWeighting.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/momentum/MidStepChargeFluxComponent_iface.hpp"
#include "plasmasim/traits/attribute/ChargeTrait.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <type_traits>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace projectedAttributes
            {
                template<size_t T_axisIdx>
                template<class T_ParticleRef>
                DEVICE_INLINE scalar_X MidStepChargeFluxComponent<T_axisIdx>::operator()(T_ParticleRef& particle) const
                {
                    scalar_X const weighting = particle[weighting_];
                    scalar_X const charge = plasmasim::traits::attribute::weightedCharge(weighting, particle);
                    vec3_X const mom = particle[momentum_];
                    scalar_X const dirMomentum = mom[T_axisIdx];
                    scalar_X const mass = plasmasim::traits::attribute::particleMassOf(weighting, particle);

                    LorentzFactor<scalar_X> calcLorentzFactor;
                    typename LorentzFactor<scalar_X>::scalarType const gamma = calcLorentzFactor(mom, mass);

                    scalar_X const particleChargeFlux = charge / sim.scaledUnits.getCellExtent().componentProduct()
                                                           *
                                                           dirMomentum / (gamma * mass);

                    return particleChargeFlux;
                }

                template<size_t T_axisIdx>
                struct UsesWeighting<MidStepChargeFluxComponent<T_axisIdx>> : std::true_type
                {
                };
            }
        }
    }
}
