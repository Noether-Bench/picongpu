
#pragma once

#include "acclib/particles/page_types.hpp"
#include "acclib/particles/memory/frames/NullPage.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    class TruePredicate
    {
    public:
        HOST_DEVICE_INLINE TruePredicate() = default;

        template<class T_ParticleRef>
        HOST_DEVICE_INLINE bool operator()(T_ParticleRef const& particle)
        {
            return true;
        }
    };

}
