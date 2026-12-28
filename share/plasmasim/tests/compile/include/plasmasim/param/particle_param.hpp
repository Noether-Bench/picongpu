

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
            struct RandomPlacementParams
            {
                static constexpr uint32_t macroPerCellCount = 25u;
            };

            using ScatterInCellAndWeight = StochasticPositionWeightImpl<RandomPlacementParams>;

        }

        constexpr scalar_X MIN_MACRO_WEIGHT = 10.0;

        namespace manipulators
        {
            struct ThinningParam
            {
                using retainedCellShape = acclib::math::CT::truncateTo<acclib::math::CT::Int<1, 1, 1>, plasmasim::spatialDims>::type;
            };

            using ThinOut = plasmasim::particles::manipulators::singlePtcl::ThinMacroParticlesPerTileCell<ThinningParam>;

            struct AnisotropicTemperatureFunctor
            {
                HOST_DEVICE_INLINE vec3_X operator()(vecD_64 const& cellCenter_SI, vec3_64 const& cellExtent_SI)
                {
                    return vec3_X{0.0005_X, 0.0005_X, 0.0_X};
                }
            };

            using AddAnisotropicTemperature = singlePtcl::FreeThermalSpread<AnisotropicTemperatureFunctor>;

        }
    }
}
