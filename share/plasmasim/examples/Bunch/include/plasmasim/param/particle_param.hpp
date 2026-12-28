

#pragma once

#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>

#include <limits>

namespace plasmasim
{
    namespace particles
    {
#ifdef PARAM_LONE_PARTICLE
        constexpr scalar_X MIN_MACRO_WEIGHT = std::numeric_limits<scalar_X>::min();
#else
        constexpr scalar_X MIN_MACRO_WEIGHT = 10.0;
#endif

        namespace manipulators
        {
            struct DriftParamReverse
            {
                static constexpr scalar_64 gamma = 5.0;
                static constexpr auto flowDirection = vec3_X(0.0, -1.0, 0.0);
            };

            using SetYDriftReverse = singlePtcl::BulkFlow<DriftParamReverse, acclib::math::operation::Assign>;

        }

        namespace placement
        {
            struct RandomStartParam
            {
                static constexpr uint32_t macroPerCellCount = NOMINAL_PARTICLES_PER_VOXEL;
            };

            using Random = StochasticImpl<RandomStartParam>;

            struct FixedOffsetParam
            {
                static constexpr uint32_t macroPerCellCount = NOMINAL_PARTICLES_PER_VOXEL;

                static constexpr auto cellLocalOffset = vec3_X(0., 0., 0.);
            };

            using FixedOffset = SinglePositionImpl<FixedOffsetParam>;
        }
    }
}
