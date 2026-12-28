#pragma once

#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>

namespace plasmasim
{
    namespace particles
    {
        constexpr scalar_X MIN_MACRO_WEIGHT = 1.0e-2;

        namespace placement
        {
            struct WideLatticeParam
            {
                using particleGridShape = mCT::truncateTo<mCT::Int<3, 2, 2>, spatialDims>::type;
            };
            using WideLattice = LatticeImpl<WideLatticeParam>;

            struct FixedOffsetParam
            {
                static constexpr uint32_t macroPerCellCount = 6u;
                static constexpr auto cellLocalOffset = vec3_X(0.25, 0.5, 0.75);
            };
            using FixedOffset = SinglePositionImpl<FixedOffsetParam>;
        }

        namespace manipulators
        {
            struct FlowParam
            {
                static constexpr scalar_64 gamma = 1.4;
                static constexpr auto flowDirection = vec3_X(0.0, 1.0, 1.0);
            };
            using AddFlow = singlePtcl::BulkFlow<FlowParam>;
            using AssignFlow = singlePtcl::BulkFlow<FlowParam, acclib::math::operation::Assign>;
            using ChargeTwo = singlePtcl::IonChargeSetter<2u>;
        }
    }
}
