
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/injectedFieldModule/traits/FunctorResolver.hpp"

namespace plasmasim::fields::injectedFieldModule::traits
{

    template<typename T_UserProfile>
    struct GetPeakEField
    {
        using ElectricFieldFunctor = detail::FunctorInjectedE<T_UserProfile>;
        static constexpr scalar_X value = ElectricFieldFunctor::Dimless::PEAK_E_FIELD;
    };

    template<typename T_UserProfile>
    constexpr scalar_X fieldAmplitude = GetPeakEField<T_UserProfile>::value;
}
