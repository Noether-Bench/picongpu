
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    using namespace acclib;

    struct MomentumVelocity
    {
        template<typename MomentumVector, typename InertiaType>
        HOST_DEVICE_INLINE MomentumVector operator()(MomentumVector const mom, InertiaType const restMass)
        {
            scalar_X const rc2 = sim.scaledUnits.getInvSpeedSquared();
            scalar_X const restMassSq = restMass * restMass;
            scalar_X const momentumNormSq = acclib::math::euclideanNormSq(mom);
            scalar_X t = math::rsqrt(precisionConvert<rootFn_X>(restMassSq + momentumNormSq * rc2));
            return t * mom;
        }
    };
}
