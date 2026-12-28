

#pragma once

#include "plasmasim/defines.hpp"

#include <cstdint>
#include <string_view>

namespace plasmasim::particles::manipulators::singlePtcl::acc
{
    namespace detail
    {
        struct ThinningParam
        {
            using retainedCellShape = acclib::math::CT::truncateTo<acclib::math::CT::Int<1, 1, 1>, plasmasim::spatialDims>::type;
        };
    }

    template<typename T_ThinningParam = detail::ThinningParam>
    struct ThinMacroParticlesPerTileCell
    {
        template<typename T_ParticleRef>
        HOST_DEVICE_INLINE void operator()(
            NdVector<plasmasim::spatialDims> const& cellOffsetFromOrigin,
            T_ParticleRef& particle)
        {
            NdVector<plasmasim::spatialDims> const tileCellSize_RT = plasmasim::TileCellSize::toRuntimeVector();
            NdVector<plasmasim::spatialDims> const keptCellIndex_RT = T_ThinningParam::retainedCellShape::toRuntimeVector();

            bool const isParticleKept = ((cellOffsetFromOrigin % tileCellSize_RT) == keptCellIndex_RT);
            if(!isParticleKept)
            {
                particle[multiplicityTag_] = 0;
                return;
            }
            else
            {
                constexpr bool weightAttrPresent
                    = acclib::traits::TagPresence<typename T_ParticleRef::PageType, weighting>::type::value;

                if constexpr(weightAttrPresent)
                    particle[weighting_] *= acclib::math::CT::extentProd<typename plasmasim::TileCellSize>::type::value;
            }
        }

        static constexpr char const* name = "ThinMacroParticlesPerTileCell";
    };
}
