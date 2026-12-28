
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/traits/TagPresence.hpp>

namespace plasmasim::plugins::farFieldEmission
{
    template<typename T_ParticleRef>
    HOST_DEVICE_INLINE bool getEmissionMask(T_ParticleRef const& particle)
    {
        constexpr bool hasEmissionMask
            = acclib::traits::TagPresence<typename T_ParticleRef::PageType, emissionMask>::type::value;
        if constexpr(hasEmissionMask)
            return particle[plasmasim::emissionMask_];
        else
            return true;
    }
}
