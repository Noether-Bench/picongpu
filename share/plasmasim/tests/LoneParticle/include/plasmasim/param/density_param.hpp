
#pragma once

#include "plasmasim/particles/speciesProfiles/profiles_iface.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        struct ArbitraryFormulaFunctor
        {
            HOST_DEVICE_INLINE scalar_X operator()(vecD_64 const& cellCenter_SI, vec3_64 const& cellExtent_SI)
            {
                acclib::math::UInt64<spatialDims> const cell_index(cellCenter_SI / cellExtent_SI.shrink<spatialDims>());

                acclib::math::UInt64<AXES3> const origin_cell(32u, 5u, 16u);

                bool isOriginCell = true;
                for(uint64_t d = 0; d < spatialDims; ++d)
                    if(cell_index[d] != origin_cell[d])
                        isOriginCell = false;

                if(isOriginCell)
                    return 1.0;

                return 0.0;
            }
        };

        using ArbitraryFormulaProfile = UserFormulaImpl<ArbitraryFormulaFunctor>;
    }
}
