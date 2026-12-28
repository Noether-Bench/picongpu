
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        template<typename T_ParamHolder>
        struct SphereEdgesImpl : public T_ParamHolder
        {
            using ParamBase = T_ParamHolder;

            template<typename T_SpeciesArg>
            struct apply
            {
                using type = SphereEdgesImpl<ParamBase>;
            };

            HOST_INLINE SphereEdgesImpl(uint32_t currentStep)
            {
            }

            HOST_DEVICE_INLINE scalar_X operator()(NdVector<spatialDims> const& absoluteCellOffset)
            {
                scalar_64 const meters_per_code_length = sim.unit.length();
                scalar_X const vacuum_height = scalar_X(ParamBase::emptyCellsY) * sim.scaledUnits.getCellExtent().y();
                vecD_X const center = precisionConvert<scalar_32>(ParamBase::profileOrigin_SI / meters_per_code_length);
                scalar_X const r = ParamBase::outerRadius_SI / meters_per_code_length;
                scalar_X const ri = ParamBase::innerRadius_SI / meters_per_code_length;
                scalar_X const exponent = ParamBase::flankSteepness_SI * meters_per_code_length;


                vecD_X const worldCellPos(
                    precisionConvert<scalar_X>(absoluteCellOffset) * sim.scaledUnits.getCellExtent().shrink<spatialDims>());

                if(worldCellPos.y() < vacuum_height)
                    return scalar_X(0.0);

                scalar_X const distance = acclib::math::euclideanNorm(worldCellPos - center);

                if(distance < ri)
                    return scalar_X(0.0);
                else if(distance <= r)
                    return scalar_X(1.0);

                else
                    return math::exp((r - distance) * exponent);
            }
        };
    }
}
