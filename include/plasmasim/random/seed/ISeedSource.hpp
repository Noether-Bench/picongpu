
#pragma once

#include "plasmasim/random/seed/SeedSources.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace random
    {
        namespace seed
        {
            template<typename T_SeedSource = seed::Value<42>>
            struct ISeedSource
            {
                uint32_t operator()() const
                {
                    return T_SeedSource{}();
                }
            };
        }
    }
}
