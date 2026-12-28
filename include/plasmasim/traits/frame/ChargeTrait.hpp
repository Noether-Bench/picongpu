
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/traits/TagPresence.hpp>

namespace plasmasim
{
    namespace traits
    {
        namespace frame
        {
            template<typename T_Page>
            HOST_DEVICE_INLINE scalar_X weightedCharge();

        }
    }
}
