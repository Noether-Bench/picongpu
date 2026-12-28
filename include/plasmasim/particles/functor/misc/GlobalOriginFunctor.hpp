
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/functor/misc/GlobalOriginFunctor_iface.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace functor
        {
            namespace misc
            {
                struct GlobalOriginFunctor
                {
                    HOST_INLINE GlobalOriginFunctor(uint32_t currentStep)
                    {
                        uint32_t const slideCount = WindowSlider::sharedInstance().readSlidesDone(currentStep);
                        GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                        NdVector<spatialDims> const localVoxelExtent = gridPartition.getLocalRegion().size;
                        deviceToGlobalOffset = gridPartition.getLocalRegion().offset;
                        deviceToGlobalOffset.y() += slideCount * localVoxelExtent.y();
                    }

                    template<typename T_Executor>
                    HOST_DEVICE_INLINE NdVector<spatialDims> operator()(
                        T_Executor const& worker,
                        NdVector<spatialDims> const& localTileCellOffset) const
                    {
                        NdVector<spatialDims> const tileCellToLocalOriginCellOffset(
                            localTileCellOffset * TileCellSize::toRuntimeVector());

                        return deviceToGlobalOffset + tileCellToLocalOriginCellOffset;
                    }

                private:
                    NdVector<spatialDims> deviceToGlobalOffset;
                };

            }
        }
    }
}
