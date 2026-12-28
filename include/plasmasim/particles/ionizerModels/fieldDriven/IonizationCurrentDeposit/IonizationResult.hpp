
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            struct IonizationResult
            {
                scalar_X fieldEnergyDrawn = 0._X;
                uint32_t freedMacroTotal = 0u;
            };
        }
    }
}
