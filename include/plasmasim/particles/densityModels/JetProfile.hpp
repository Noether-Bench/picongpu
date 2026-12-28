
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        template<typename T_ParamHolder>
        struct JetProfileImpl : public T_ParamHolder
        {
            using ParamBase = T_ParamHolder;

            template<typename T_SpeciesArg>
            struct apply
            {
                using type = JetProfileImpl<ParamBase>;
            };

            HOST_INLINE JetProfileImpl(uint32_t currentStep)
            {
            }

            HOST_DEVICE_INLINE scalar_X operator()(NdVector<spatialDims> const& absoluteCellOffset)
            {
                vecD_X const worldCellPosNd(
                    precisionConvert<scalar_X>(absoluteCellOffset) * sim.scaledUnits.getCellExtent().shrink<spatialDims>());


                auto const worldCellPos = [&]
                {
                    if constexpr(spatialDims == 2)
                    {
                        return vec3_X{worldCellPosNd[0], worldCellPosNd[1], 0.0_X};
                    }
                    else
                    {
                        return worldCellPosNd;
                    }
                }();
                constexpr vec3_X anchorPosition
                    = precisionConvert<scalar_X>(ParamBase::jetOrigin_SI / sim.unit.length());
                vec3_X const cellOffsetFromCenter = worldCellPos - anchorPosition;
                constexpr vec3_X jetDirection = ParamBase::jetDirection;
                scalar_X const r = math::euclideanNorm(math::cross(cellOffsetFromCenter, jetDirection)) / math::euclideanNorm(jetDirection);


                constexpr scalar_X jetRadius = static_cast<scalar_X>(ParamBase::jetRadius_SI / sim.unit.length());

                scalar_X speciesDensity = 0.0;
                if constexpr(ParamBase::rampLength_SI == 0.0 || ParamBase::rampCutoff_SI == 0.0)
                {
                    speciesDensity = (r < jetRadius) ? 1.0 : 0.0;
                }
                else
                {
                    constexpr scalar_X rampLength
                        = precisionConvert<scalar_X>(ParamBase::rampLength_SI / sim.unit.length());
                    constexpr scalar_X rampCutoff
                        = precisionConvert<scalar_X>(ParamBase::rampCutoff_SI / sim.unit.length());
                    scalar_X const ramp_inner_radius
                        = math::sqrt(jetRadius * jetRadius - rampLength * rampLength) - rampLength;

                    if(r < ramp_inner_radius)
                    {
                        speciesDensity = 1.0;
                    }
                    else if(r < (ramp_inner_radius + rampCutoff))
                    {
                        scalar_X const distance = r - ramp_inner_radius;
                        speciesDensity = math::exp(-distance / rampLength);
                    }
                }
                speciesDensity *= ParamBase::densityScale;
                return speciesDensity;
            }
        };
    }
}
