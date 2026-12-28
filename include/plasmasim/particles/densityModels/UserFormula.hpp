
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/densityModels/IDensityProfile.hpp"
#include "plasmasim/particles/functor/User.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        template<typename T_UserCallable>
        struct UserFormulaImpl : public particles::functor::User<T_UserCallable>
        {
            using CustomFunctor = particles::functor::User<T_UserCallable>;

            template<typename T_SpeciesArg>
            struct apply
            {
                using type = UserFormulaImpl<CustomFunctor>;
            };

            HOST_INLINE UserFormulaImpl(uint32_t currentStep, IdCounter idCounter) : CustomFunctor(currentStep, idCounter)
            {
            }

            HOST_DEVICE_INLINE scalar_X operator()(NdVector<spatialDims> const& absoluteCellOffset)
            {
                scalar_64 const metersPerCodeLength(sim.unit.length());
                vec3_64 const cellExtent_SI(precisionConvert<scalar_64>(sim.scaledUnits.getCellExtent()) * metersPerCodeLength);
                vecD_64 const totalCellCenter
                    = precisionConvert<scalar_64>(absoluteCellOffset) + vecD_64::create(0.5);
                vecD_64 const cellCenter_SI(totalCellCenter * cellExtent_SI.shrink<spatialDims>());

                return CustomFunctor::operator()(cellCenter_SI, cellExtent_SI);
            }
        };
    }
}
