
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/placement/strategies/SinglePosition_iface.hpp"
#include "plasmasim/particles/placement/detail/RealToMacroSplit_iface.hpp"

#include <acclib/traits/TagPresence.hpp>

namespace plasmasim::particles::placement::acc
{
    template<typename T_ParamHolder>
    struct SinglePositionImpl
    {
        template<typename T_ParticleRef>
        HOST_DEVICE_INLINE void operator()(T_ParticleRef& particle)
        {
            constexpr auto placementOffset = T_ParamHolder::cellLocalOffset;
            particle[position_] = placementOffset.template shrink<spatialDims>();

            constexpr bool weightAttrPresent
                = acclib::traits::TagPresence<typename T_ParticleRef::PageType, weighting>::type::value;
            if constexpr(weightAttrPresent)
                particle[weighting_] = m_macroWeight;
        }

        template<typename T_ParticleRef>
        HOST_DEVICE_INLINE uint32_t macroCountForCell(scalar_X const expectedPartsPerCell)
        {
            constexpr bool weightAttrPresent
                = acclib::traits::TagPresence<typename T_ParticleRef::PageType, weighting>::type::value;


            if constexpr(weightAttrPresent)
            {
                return placement::detail::RealToMacroSplit{}(
                    expectedPartsPerCell,
                    T_ParamHolder::macroPerCellCount,
                    m_macroWeight);
            }
            else
            {
                return T_ParamHolder::macroPerCellCount;
            }
        }

    private:
        scalar_X m_macroWeight;
    };

}
