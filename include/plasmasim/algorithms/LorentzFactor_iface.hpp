
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    template<typename T_NumericType = scalar_X>
    struct LorentzFactor
    {
        using scalarType = T_NumericType;

        template<typename T_MomentumType, typename T_RestMassType>
        HOST_DEVICE_INLINE scalarType operator()(T_MomentumType const& mom, T_RestMassType const mass) const;
    };

    template<typename T_NumericType, typename T_MomentumType, typename T_RestMassType>
    HOST_DEVICE_INLINE T_NumericType gamma(T_MomentumType const& mom, T_RestMassType const mass)
    {
        return LorentzFactor<T_NumericType>{}(mom, mass);
    }

}
