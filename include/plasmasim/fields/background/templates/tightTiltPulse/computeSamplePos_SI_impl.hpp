

#pragma once

#include "plasmasim/fields/background/templates/tightTiltPulse/fieldComponentCount.hpp"

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/types.hpp>

namespace plasmasim
{
    namespace templates
    {
        namespace tightTiltPulse
        {
            namespace detail
            {
                struct PulseFocus
                {
                    scalar_64 meters_per_code_length;
                    scalar_64 focal_pos_SI;
                    scalar_64 focus_z_shift_SI;
                    scalar_X phi;
                };

                HOST_DEVICE_INLINE acclib::math::Vector<vecD_64, fieldComponentCount> computeSamplePos_SI(
                    vecD_X const& tileCellCoord,
                    NdVector<spatialDims> const& halfGlobalSize,
                    acclib::math::Vector<vecD_X, fieldComponentCount> const& staggeredPositions,
                    PulseFocus const& focus)
                {
                    vecD_64 const cellSpacing(plasmasim::sim.scaledUnits.getCellExtent().shrink<spatialDims>());
                    vecD_64 const cellExtentSI = cellSpacing * focus.meters_per_code_length;

                    vecD_X pulseCenterCells = precisionConvert<scalar_X>(halfGlobalSize);
                    pulseCenterCells.y() = scalar_X(focus.focal_pos_SI / cellExtentSI.y());
                    if constexpr(spatialDims == AXES3)
                        pulseCenterCells[spatialDims - 1]
                            += scalar_X(focus.focus_z_shift_SI / cellExtentSI[spatialDims - 1]);

                    acclib::math::Vector<vecD_X, fieldComponentCount> samplePosCells = staggeredPositions;

                    acclib::math::Vector<vecD_64, fieldComponentCount> samplePos_SI;

                    for(uint32_t i = 0; i < fieldComponentCount; ++i)
                    {
                        samplePosCells[i] += (tileCellCoord - pulseCenterCells);
                        samplePos_SI[i] = precisionConvert<scalar_64>(samplePosCells[i]) * cellExtentSI;
                    }

                    return samplePos_SI;
                }

            }
        }
    }
}
