

#pragma once

#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>

namespace plasmasim
{
    namespace particles
    {
        constexpr scalar_X MIN_MACRO_WEIGHT = 10.0;

        namespace manipulators
        {
            struct FlowParamElectrons
            {
                static constexpr scalar_64 gamma = 1.021;
                static constexpr auto flowDirection = vec3_X(0.0, 0.0, 1.0);
            };

            using SetZFlowElectrons = singlePtcl::BulkFlow<FlowParamElectrons, acclib::math::operation::Assign>;

            struct FlowParamIons
            {
                static constexpr scalar_64 gamma = 1.021;
                static constexpr auto flowDirection = vec3_X(0.0, 0.0, -1.0);
            };

            using SetZFlowIons = singlePtcl::BulkFlow<FlowParamIons, acclib::math::operation::Assign>;

            struct ThermalSpreadParam
            {
                static constexpr scalar_64 temperature = 0.005;
            };

            using ApplyThermalSpread = singlePtcl::ThermalSpread<ThermalSpreadParam>;

        }

        namespace placement
        {
            struct LatticeParam
            {
                using particleGridShape = mCT::truncateTo<mCT::Int<2, 2, 1>, spatialDims>::type;
            };

            using Quiet = LatticeImpl<LatticeParam>;

        }
    }
}
