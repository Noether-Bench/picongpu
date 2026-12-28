
#pragma once

#include "plasmasim/particles/speciesProfiles/profiles_iface.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        struct GaussianGasParams
        {
            static constexpr scalar_X exponentScale = -1.0;
            static constexpr scalar_X exponentPower = 4.0;

            static constexpr uint32_t emptyCellsY = 50;

            static constexpr scalar_64 leftLobeCenter_SI = 8.0e-5;
            static constexpr scalar_64 rightLobeCenter_SI = 10.0e-5;

            static constexpr scalar_64 leftLobeWidth_SI = 8.0e-5;
            static constexpr scalar_64 rightLobeWidth_SI = 8.0e-5;

            static constexpr scalar_X densityScale = 1._X;
        };

        using Gaussian = GaussFlankImpl<GaussianGasParams>;
    }
}
