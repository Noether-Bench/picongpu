
#pragma once

#include "plasmasim/algorithms/LorentzFactor.hpp"
#include "plasmasim/defines.hpp"

namespace plasmasim
{
    using namespace acclib;

    template<typename T_NumericType = scalar_X>
    struct KineticEnergy
    {
        using ValueType = T_NumericType;

        template<typename MomentumVector, typename InertiaType>
        HOST_DEVICE_INLINE ValueType operator()(MomentumVector const& mom, InertiaType const& mass)
        {
            auto const momentum = precisionConvert<ValueType>(mom);
            if(mass == InertiaType(0.0))
                return masslessEnergy(momentum);

            ValueType const gamma = LorentzFactor<ValueType>()(mom, mass);
            if(gamma < LORENTZ_THRESH)
                return nonRelativisticEnergy(momentum, mass);
            return relativisticEnergy(gamma, mass);
        }

    private:
        template<typename T_Momentum>
        HOST_DEVICE_INLINE static ValueType masslessEnergy(T_Momentum const& momentum)
        {
            return sim.scaledUnits.getLightVelocity() * acclib::math::euclideanNorm(momentum);
        }

        template<typename T_Momentum, typename InertiaType>
        HOST_DEVICE_INLINE static ValueType nonRelativisticEnergy(T_Momentum const& momentum, InertiaType const& mass)
        {
            ValueType const momentumSq = acclib::math::euclideanNormSq(momentum);
            return momentumSq / (ValueType(2.0) * mass);
        }

        template<typename InertiaType>
        HOST_DEVICE_INLINE static ValueType relativisticEnergy(ValueType const gamma, InertiaType const& mass)
        {
            constexpr ValueType c2 = sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity();
            return (gamma - ValueType(1.0)) * mass * c2;
        }
    };

}
