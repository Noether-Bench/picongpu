

#pragma once

#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>

namespace plasmasim
{
    namespace particles
    {
        constexpr scalar_X MIN_MACRO_WEIGHT = 10.0;

        namespace placement
        {
            struct RandomStartParam
            {
                static constexpr uint32_t macroPerCellCount = 2u;
            };


            using Random = StochasticImpl<RandomStartParam>;

        }

        namespace manipulators
        {
            using SetNeutralChargeState = singlePtcl::IonChargeSetter<0u>;

        }
    }
}
