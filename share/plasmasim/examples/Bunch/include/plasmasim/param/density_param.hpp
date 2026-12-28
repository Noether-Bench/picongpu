
#pragma once

#include "plasmasim/particles/speciesProfiles/profiles_iface.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        struct GaussianBlobParam
        {
            static constexpr scalar_X exponentScale = -0.5;
            static constexpr scalar_X exponentPower = 2.0;

            static constexpr uint32_t emptyCellsY = 50;

            static constexpr vecD_64 profileOrigin_SI = vec3_64(2.56e-6, 3.2e-6, 2.56e-6).shrink<spatialDims>();

            static constexpr vecD_64 blobWidth_SI = vec3_64(6.0e-6, 6.0e-6, 6.0e-6).shrink<spatialDims>();
        };

        using GaussianBlob = RadialCloudImpl<GaussianBlobParam>;

        struct ArbitraryFormulaFunctor
        {
            HOST_DEVICE_INLINE scalar_X operator()(vecD_64 const& cellCenter_SI, vec3_64 const& cellExtent_SI)
            {
                vec3_64 const origin_position_SI(2.56e-6, 3.2e-6, 2.56e-6);

                acclib::math::UInt64<spatialDims> const cell_index(cellCenter_SI / cellExtent_SI.shrink<spatialDims>());

                acclib::math::UInt64<spatialDims> const origin_cell(
                    precisionConvert<uint64_t>(
                        math::floor(origin_position_SI.shrink<spatialDims>() / cellExtent_SI.shrink<spatialDims>())));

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
