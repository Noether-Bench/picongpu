
#pragma once

#include "plasmasim/algorithms/LorentzFactor_iface.hpp"
#include "plasmasim/defines.hpp"

namespace plasmasim
{
    template<typename T_NumericType>
    template<typename T_MomentumType, typename T_RestMassType>
    HOST_DEVICE_INLINE T_NumericType LorentzFactor<T_NumericType>::operator()(T_MomentumType const& mom, T_RestMassType const mass) const
    {
        scalarType const momentumNormSq = acclib::math::euclideanNormSq(precisionConvert<scalarType>(mom));
        constexpr scalarType c2 = sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity();

        scalarType const inv_rest_energy_sq = scalarType(1.0) / precisionConvert<scalarType>(mass * mass * c2);

        return math::sqrt(precisionConvert<scalarType>(scalarType(1.0) + momentumNormSq * inv_rest_energy_sq));
    }

}
