

#pragma once

#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>

#include <limits>

namespace plasmasim
{
    namespace particles
    {
        constexpr scalar_X MIN_MACRO_WEIGHT = std::numeric_limits<scalar_X>::min();

        namespace manipulators
        {
            struct FlowParam
            {
                static constexpr scalar_64 gamma = 1.1547;
                static constexpr auto flowDirection = vec3_X(1.0, 0.0, 0.0);
            };

            using SetXFlow = singlePtcl::BulkFlow<FlowParam, acclib::math::operation::Assign>;

        }

        namespace placement
        {
            struct FixedOffsetParam
            {
                static constexpr uint32_t macroPerCellCount = 1u;

                static constexpr auto cellLocalOffset = vec3_X(0., 0., 0.);
            };

            using FixedOffset = SinglePositionImpl<FixedOffsetParam>;

        }
    }
}
