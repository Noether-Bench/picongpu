
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        template<typename T_ParamHolder>
        struct RampDecayImpl : public T_ParamHolder
        {
            using ParamBase = T_ParamHolder;

            template<typename T_SpeciesArg>
            struct apply
            {
                using type = RampDecayImpl<ParamBase>;
            };

            HOST_INLINE RampDecayImpl(uint32_t currentStep)
            {
            }

            HOST_DEVICE_INLINE scalar_X operator()(NdVector<spatialDims> const& absoluteCellOffset)
            {
                scalar_X const vacuum_height = scalar_X(ParamBase::emptyCellsY) * sim.scaledUnits.getCellExtent().y();
                scalar_X const gas_slope = ParamBase::rampSlope_SI * sim.unit.length();
                scalar_X const gas_decay = ParamBase::rampDecay_SI * sim.unit.length();
                scalar_X const gas_y_limit = ParamBase::rampTopY_SI / sim.unit.length();

                vecD_X const worldCellPos(
                    precisionConvert<scalar_X>(absoluteCellOffset) * sim.scaledUnits.getCellExtent().shrink<spatialDims>());
                auto speciesDensity = scalar_X(0.0);

                if(worldCellPos.y() < vacuum_height)
                    return speciesDensity;

                if(worldCellPos.y() <= gas_y_limit)
                    speciesDensity = gas_slope * worldCellPos.y() + ParamBase::rampOffset;
                else
                    speciesDensity = math::exp((worldCellPos.y() - gas_y_limit) * gas_decay);

                if(speciesDensity < scalar_X(0.0))
                    speciesDensity = scalar_X(0.0);

                return speciesDensity;
            }
        };
    }
}
