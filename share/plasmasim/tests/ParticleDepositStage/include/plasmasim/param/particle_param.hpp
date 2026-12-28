

#pragma once

#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>
#include <acclib/random/distributions/Uniform.hpp>

#include <limits>

#ifndef PARAM_VELOCITY_X
#    define PARAM_VELOCITY_X 1
#endif
#ifndef PARAM_VELOCITY_Y
#    define PARAM_VELOCITY_Y 0
#endif
#ifndef PARAM_VELOCITY_Z
#    define PARAM_VELOCITY_Z 0
#endif

namespace plasmasim
{
    namespace particles
    {
        constexpr scalar_X MIN_MACRO_WEIGHT = std::numeric_limits<scalar_X>::min();

        namespace manipulators
        {
            struct FlowParam
            {
                static constexpr scalar_64 gamma = 22.366272;
                static constexpr auto flowDirection = vec3_X(PARAM_VELOCITY_X, PARAM_VELOCITY_Y, PARAM_VELOCITY_Z);
            };

            using SetFlow = singlePtcl::BulkFlow<FlowParam, acclib::math::operation::Assign>;

        }

        namespace placement
        {
            struct FixedOffsetParam
            {
                static constexpr uint32_t macroPerCellCount = 1u;

                static constexpr auto cellLocalOffset = vec3_X(0.9, 0.8, 0.7);
            };

            using FixedOffset = SinglePositionImpl<FixedOffsetParam>;

        }
    }
}
