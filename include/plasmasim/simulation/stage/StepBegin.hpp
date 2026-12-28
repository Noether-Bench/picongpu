
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/functor/Call.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            struct StepBegin
            {
                void operator()(uint32_t const step) const;
            };

        }
    }
}
