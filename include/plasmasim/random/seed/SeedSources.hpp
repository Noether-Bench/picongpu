
#pragma once

#include <cstdint>

namespace plasmasim
{
    namespace random
    {
        namespace seed
        {
            template<uint32_t T_fixedSeed>
            struct Value
            {
                uint32_t operator()() const
                {
                    return T_fixedSeed;
                }
            };

            struct ClockSeedSource
            {
                uint32_t operator()() const;
            };

            struct EnvironmentSeedSource
            {
                uint32_t operator()() const;
            };

        }
    }
}
