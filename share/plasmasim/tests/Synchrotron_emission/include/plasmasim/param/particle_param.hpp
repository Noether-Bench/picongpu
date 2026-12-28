

#pragma once

#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace manipulators
        {
            struct DriftParamReverse
            {
                static constexpr scalar_64 gamma = 1.000e+03;
                static constexpr auto flowDirection = vec3_X(0.0, -1.0, 0.0);
            };

            using SetYDriftReverse = singlePtcl::BulkFlow<DriftParamReverse, acclib::math::operation::Assign>;
        }

        constexpr scalar_X MIN_MACRO_WEIGHT = 1.0;

        namespace placement
        {
            struct RandomStartParam
            {
                static constexpr uint32_t macroPerCellCount = 40u;
            };


            using Random = StochasticImpl<RandomStartParam>;

        }
    }
}
