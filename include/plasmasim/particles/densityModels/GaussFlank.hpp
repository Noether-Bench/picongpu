
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        template<typename T_ParamHolder>
        struct GaussFlankImpl : public T_ParamHolder
        {
            using ParamBase = T_ParamHolder;

            template<typename T_SpeciesArg>
            struct apply
            {
                using type = GaussFlankImpl<ParamBase>;
            };

            HOST_INLINE GaussFlankImpl(uint32_t currentStep)
            {
            }

            HOST_DEVICE_INLINE scalar_X operator()(NdVector<spatialDims> const& absoluteCellOffset)
            {
                if(static_cast<uint32_t>(absoluteCellOffset.y()) < ParamBase::emptyCellsY)
                {
                    return 0._X;
                }

                vecD_X const worldCellPos(
                    precisionConvert<scalar_X>(absoluteCellOffset) * sim.scaledUnits.getCellExtent().shrink<spatialDims>());

                constexpr scalar_X gasPeakLeft
                    = static_cast<scalar_X>(ParamBase::leftLobeCenter_SI / sim.unit.length());
                constexpr scalar_X gasPeakRight
                    = static_cast<scalar_X>(ParamBase::rightLobeCenter_SI / sim.unit.length());
                constexpr scalar_X gasWidthLeft = static_cast<scalar_X>(ParamBase::leftLobeWidth_SI / sim.unit.length());
                constexpr scalar_X gasWidthRight
                    = static_cast<scalar_X>(ParamBase::rightLobeWidth_SI / sim.unit.length());

                auto exponent = 0._X;
                if(worldCellPos.y() < gasPeakLeft)
                {
                    exponent = math::abs((worldCellPos.y() - gasPeakLeft) / gasWidthLeft);
                }
                else if(worldCellPos.y() >= gasPeakRight)
                {
                    exponent = math::abs((worldCellPos.y() - gasPeakRight) / gasWidthRight);
                }

                constexpr scalar_X exponentPower = ParamBase::exponentPower;
                constexpr scalar_X exponentScale = ParamBase::exponentScale;
                constexpr scalar_X densityGenerator = ParamBase::densityScale;

                scalar_X const speciesDensity = densityGenerator * math::exp(exponentScale * math::pow(exponent, exponentPower));
                return speciesDensity;
            }
        };
    }
}
