

#pragma once

#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace placement
        {
            struct LatticeParam
            {
                using particleGridShape = mCT::truncateTo<
                    mCT::Int<NOMINAL_PARTICLES_PER_VOXEL / 5, NOMINAL_PARTICLES_PER_VOXEL / 5, 1>,
                    spatialDims>::type;
            };

            using Quiet = LatticeImpl<LatticeParam>;

        }

        constexpr scalar_X MIN_MACRO_WEIGHT = 10.0;

        namespace manipulators
        {
            struct FlowParamPositive
            {
                static constexpr scalar_64 gamma = 1.021;
                static constexpr auto flowDirection = vec3_X(1.0, 0.0, 0.0);
            };

            using SetXFlowPositive = singlePtcl::BulkFlow<FlowParamPositive, acclib::math::operation::Assign>;

            struct DriftParamReverse
            {
                static constexpr scalar_64 gamma = 1.021;
                static constexpr auto flowDirection = vec3_X(-1.0, 0.0, 0.0);
            };

            using SetXFlowNegative = singlePtcl::BulkFlow<DriftParamReverse, acclib::math::operation::Assign>;

            struct ThermalSpreadParam
            {
                static constexpr scalar_64 temperature = 0.0005;
            };

            using ApplyThermalSpread = singlePtcl::ThermalSpread<ThermalSpreadParam>;

        }
    }
}
