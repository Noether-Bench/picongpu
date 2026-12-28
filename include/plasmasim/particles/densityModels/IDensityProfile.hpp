
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/densityModels/IDensityProfile_iface.hpp"

#include <cstdlib>

namespace plasmasim
{
    namespace speciesProfiles
    {
        template<typename T_UserProfile>
        struct IDensityProfile : private T_UserProfile
        {
            template<typename LazyFunctor = T_UserProfile>
            HOST_INLINE IDensityProfile(
                uint32_t currentStep,
                IdCounter,
                std::enable_if_t<
                    !std::is_default_constructible_v<LazyFunctor>
                    && std::is_constructible_v<LazyFunctor, uint32_t>>* = 0)
                : T_UserProfile(currentStep)
            {
            }

            template<typename LazyFunctor = T_UserProfile>
            HOST_INLINE IDensityProfile(
                uint32_t currentStep,
                IdCounter idCounter,
                std::enable_if_t<
                    !std::is_default_constructible_v<LazyFunctor>
                    && std::is_constructible_v<LazyFunctor, uint32_t, IdCounter>>* = 0)
                : T_UserProfile(currentStep, idCounter)
            {
            }


            HOST_DEVICE_INLINE scalar_X operator()(acclib::NdVector<spatialDims> const& absoluteCellOffset)
            {
                return T_UserProfile::operator()(absoluteCellOffset);
            }
        };

    }
}
