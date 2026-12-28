

#pragma once

#include "plasmasim/particles/speciesProfiles/profiles_iface.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        struct RampedFoilFunctor
        {
            HOST_DEVICE_INLINE scalar_X operator()(vecD_64 const& cellCenter_SI, vec3_64 const& cellExtent_SI)
            {
                scalar_64 const y(cellCenter_SI.y() * 1.e6);

                constexpr scalar_64 y0(0.5);
                constexpr scalar_64 y1(y0 + 1.0);
                constexpr scalar_64 L(10.e-3);
                constexpr scalar_64 cutoff_length(4. * L);

                scalar_64 accumulatedDensity = 0.0;

                if(y < y0 && (y0 - y) < cutoff_length)
                    accumulatedDensity = math::exp((y - y0) / L);
                if(y > y1 && (y - y1) < cutoff_length)
                    accumulatedDensity = math::exp((y1 - y) / L);
                if(y >= y0 && y <= y1)
                    accumulatedDensity = 1.0;

                accumulatedDensity *= scalar_64(accumulatedDensity >= 0.0);
                return accumulatedDensity;
            }
        };

        using RampedFoilProfile = UserFormulaImpl<RampedFoilFunctor>;

        using EveryFourthCellProfile = SubsampledGridImpl<mCT::UInt32<4, 4, 4>>;
    }
}
