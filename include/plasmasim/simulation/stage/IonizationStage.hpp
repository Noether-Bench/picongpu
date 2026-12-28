
#pragma once

#include "plasmasim/defines.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            class IonizationStage
            {
            public:
                IonizationStage(TilingDesc const cellSetup) : cellSetup(cellSetup)
                {
                }

                void operator()(uint32_t const step) const;

            private:
                TilingDesc cellSetup;
            };

        }
    }
}
