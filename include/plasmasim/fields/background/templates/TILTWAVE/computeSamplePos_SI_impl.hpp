

#pragma once

#include "plasmasim/fields/background/templates/TILTWAVE/fieldComponentCount.hpp"

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/types.hpp>

namespace plasmasim
{
    namespace templates
    {
        namespace twts
        {
            namespace detail
            {
                //! placement of the pulse in the global domain
                struct PulseGeometry
                {
                    NdVector<spatialDims> halfGlobalSize;
                    scalar_64 meters_per_code_length;
                    scalar_64 focal_pos_SI;
                    scalar_X phi;
                };

                HOST_DEVICE_INLINE acclib::math::Vector<vecD_64, fieldComponentCount> computeSamplePos_SI(
                    NdVector<spatialDims> const& tileCellCoord,
                    acclib::math::Vector<vecD_X, fieldComponentCount> const& staggeredPositions,
                    PulseGeometry const& geometry)
                {
                    vecD_64 const cellSpacing(plasmasim::sim.scaledUnits.getCellExtent().shrink<spatialDims>());
                    vecD_64 const cellExtentSI = cellSpacing * geometry.meters_per_code_length;

                    vecD_X pulseCenterCells = precisionConvert<scalar_X>(geometry.halfGlobalSize);
                    pulseCenterCells.y() = scalar_X(geometry.focal_pos_SI / cellExtentSI.y());

                    vecD_X const cellFromCenter = precisionConvert<scalar_X>(tileCellCoord) - pulseCenterCells;

                    acclib::math::Vector<vecD_64, fieldComponentCount> samplePos_SI;

                    for(uint32_t i = 0; i < fieldComponentCount; ++i)
                    {
                        vecD_X const samplePosCells = staggeredPositions[i] + cellFromCenter;
                        samplePos_SI[i] = precisionConvert<scalar_64>(samplePosCells) * cellExtentSI;
                    }

                    for(uint32_t i = 0; i < fieldComponentCount; ++i)
                        samplePos_SI[i] = rotatePos(samplePos_SI[i], geometry.phi);

                    return samplePos_SI;
                }

            }
        }
    }
}
