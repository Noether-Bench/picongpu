
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        struct UniformImpl
        {
            template<typename T_SpeciesArg>
            struct apply
            {
                using type = UniformImpl;
            };

            HOST_INLINE UniformImpl(uint32_t currentStep)
            {
            }

            HOST_DEVICE_INLINE scalar_X operator()(NdVector<spatialDims> const& absoluteCellOffset)
            {
                return scalar_X(1.0);
            }
        };
    }
}
