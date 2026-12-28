
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/traits/frame/MassAccessor.hpp"

namespace plasmasim
{
    namespace traits
    {
        namespace attribute
        {
            template<typename T_ParticleRef>
            HOST_DEVICE_INLINE scalar_X particleMassOf(scalar_X const weighting, T_ParticleRef const& particle)
            {
                using ParticleRef = T_ParticleRef;
                return plasmasim::traits::frame::particleMassOf<typename ParticleRef::PageType>() * weighting;
            }

        }
    }
}
