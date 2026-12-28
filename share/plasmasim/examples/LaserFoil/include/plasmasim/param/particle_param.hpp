

#pragma once

#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"
#include "plasmasim/particles/traits/AtomicNumberResolver.hpp"

#include <acclib/math/operation.hpp>

namespace plasmasim
{
    namespace particles
    {
        constexpr scalar_X MIN_MACRO_WEIGHT = 0.0000001;

        namespace manipulators
        {
            using SinglyIonized = singlePtcl::IonChargeSetter<1u>;

            using DoublyIonized = singlePtcl::IonChargeSetter<2u>;


            using ScatterInCell = singlePtcl::ScatterInCell;
        }

        namespace placement
        {
            struct RandomStartParam
            {
                static constexpr uint32_t macroPerCellCount = 6u;
            };

            using Random = StochasticImpl<RandomStartParam>;

            struct FixedOffsetParam
            {
                static constexpr uint32_t macroPerCellCount = 1u;

                static constexpr auto cellLocalOffset = vec3_X(0., 0., 0.);
            };

            using FixedOffset = SinglePositionImpl<FixedOffsetParam>;

        }
    }
}
