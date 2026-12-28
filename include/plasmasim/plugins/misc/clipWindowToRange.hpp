
#pragma once

#include "plasmasim/simulation/control/DomainSlice.hpp"

#include <acclib/mappings/simulation/GridPartition.hpp>
#include <acclib/moduleSystem/parseSlice.hpp>

#include <algorithm>
#include <string>

namespace plasmasim
{
    namespace plugins
    {
        namespace misc
        {
            template<uint32_t T_spaceDim>
            inline DomainSlice clipWindowToRange(
                acclib::GridPartition<T_spaceDim> const& dataGrid,
                DomainSlice const& sourceWindow,
                std::string const& rangeSpec)
            {
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();

                auto parsedRanges = acclib::moduleSystem::parseRangeSlice(rangeSpec);

                DomainSlice clippedWindow = sourceWindow;
                for(uint32_t d = 0; d < parsedRanges.size() && d < spatialDims; ++d)
                {
                    auto range = parsedRanges[d];
                    uint32_t const windowOrigin = sourceWindow.globalDimensions.offset[d];
                    uint32_t const windowExtent = sourceWindow.globalDimensions.size[d];
                    uint32_t const windowLimit = windowOrigin + windowExtent;
                    uint32_t const sliceLowIndex = range.values[0];
                    uint32_t const rangeEnd = std::min(range.values[1], windowLimit);

                    uint32_t const clippedBegin = std::min(sliceLowIndex + windowOrigin, windowLimit);
                    uint32_t const clippedEnd = std::min(rangeEnd + windowOrigin, windowLimit);
                    uint32_t const clippedSize = clippedEnd - clippedBegin;

                    clippedWindow.globalDimensions.offset[d] = clippedBegin;
                    clippedWindow.globalDimensions.size[d] = clippedSize;

                    clippedWindow.localDimensions.offset[d]
                        = std::max(0, gridPartition.getLocalRegion().offset[d] - static_cast<int>(clippedBegin));


                    if(static_cast<int>(clippedEnd) <= gridPartition.getLocalRegion().offset[d]
                       || gridPartition.getLocalRegion().size[d] + gridPartition.getLocalRegion().offset[d]
                              < static_cast<int>(clippedBegin))
                        clippedWindow.localDimensions.size[d] = 0;
                    else
                    {
                        auto localRangeStart
                            = std::max(gridPartition.getLocalRegion().offset[d], static_cast<int>(clippedBegin));
                        auto domainClampedEnd = std::min(
                            gridPartition.getLocalRegion().offset[d] + gridPartition.getLocalRegion().size[d],
                            static_cast<int>(clippedEnd));

                        clippedWindow.localDimensions.size[d] = domainClampedEnd - localRangeStart;
                    }

                    if(clippedWindow.localDimensions.size[d] == 0)
                        clippedWindow.localDimensions.offset[d] = 0;
                }
                return clippedWindow;
            }
        }
    }
}
