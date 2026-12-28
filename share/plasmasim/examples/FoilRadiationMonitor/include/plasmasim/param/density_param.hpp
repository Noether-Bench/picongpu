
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

            static constexpr uint32_t emptyCellsY = 0u;

            static constexpr vecD_64 profileOrigin_SI
                = vec3_64(32 * 0.16e-6 / 2.0, 0.256e-5, 32 * 0.16e-6 / 2.0).shrink<spatialDims>();

            static constexpr vecD_64 blobWidth_SI = vec3_64(0.5e-6, 0.4e-6, 0.5e-6).shrink<spatialDims>();
        };

        using GaussianBlob = RadialCloudImpl<GaussianBlobParam>;
    }
}
