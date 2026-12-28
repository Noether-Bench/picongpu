
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim::fields::injectedFieldModule
{
    struct NoOpFunctor
    {
        HOST_INLINE NoOpFunctor(scalar_X const currentStep, vec3_64 const siFieldUnits)
        {
        }

        HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
        {
            return vec3_X::create(0.0_X);
        }
    };
}
