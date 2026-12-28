

#pragma once

#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>

namespace plasmasim
{
    namespace particles
    {
        constexpr scalar_X MIN_MACRO_WEIGHT = 1.0;

        namespace manipulators
        {
            struct FlowParam
            {
                static constexpr scalar_64 gamma = 100.0;
                static constexpr auto flowDirection = vec3_X(1.0, 1.0, 0.0);
            };

            using SetXYFlow = singlePtcl::BulkFlow<FlowParam, acclib::math::operation::Assign>;

        }

        namespace placement
        {
            struct RandomStartParam
            {
                static constexpr uint32_t macroPerCellCount = 50u;
            };

            using Random = StochasticImpl<RandomStartParam>;

        }
    }
}
