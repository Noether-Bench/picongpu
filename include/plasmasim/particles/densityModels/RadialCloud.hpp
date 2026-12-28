
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        template<typename T_ParamHolder>
        struct RadialCloudImpl : public T_ParamHolder
        {
            using ParamBase = T_ParamHolder;

            template<typename T_SpeciesArg>
            struct apply
            {
                using type = RadialCloudImpl<ParamBase>;
            };

            HOST_INLINE RadialCloudImpl(uint32_t currentStep)
            {
            }

            HOST_DEVICE_INLINE scalar_X operator()(NdVector<spatialDims> const& absoluteCellOffset)
            {
                scalar_64 const meters_per_code_length = sim.unit.length();
                scalar_X const vacuum_height = scalar_X(ParamBase::emptyCellsY) * sim.scaledUnits.getCellExtent().y();
                constexpr auto anchorSI = ParamBase::profileOrigin_SI;
                vecD_X const center = precisionConvert<scalar_X>(anchorSI / meters_per_code_length);
                constexpr auto widthSI = ParamBase::blobWidth_SI;
                vecD_X const sigma = precisionConvert<scalar_X>(widthSI / meters_per_code_length);

                vecD_X const worldCellPos(
                    precisionConvert<scalar_X>(absoluteCellOffset) * sim.scaledUnits.getCellExtent().shrink<spatialDims>());

                if(worldCellPos.y() < vacuum_height)
                    return scalar_X(0.0);

                vecD_X const normOffset = (worldCellPos - center) / sigma;
                scalar_X const exponent = acclib::math::euclideanNorm(normOffset);

                scalar_X const power = ParamBase::exponentPower;
                scalar_X const factor = ParamBase::exponentScale;
                scalar_X const speciesDensity = math::exp(factor * math::pow(exponent, power));

                return speciesDensity;
            }
        };
    }
}
