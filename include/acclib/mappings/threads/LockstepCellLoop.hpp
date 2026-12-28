

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/dimensions/TileDescription.hpp"
#include "acclib/workerTeam.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_DataRegion>
    class LockstepCellLoop
    {
    private:
        using CoreRegionSize = typename T_DataRegion::TileCellSize;
        using FullRegionSize = typename T_DataRegion::FullTileSize;
        using LeadingOffset = typename T_DataRegion::LeadingOffset;

        static constexpr uint32_t dim = T_DataRegion::Dim;

    public:
        template<typename T_Executor, typename T_Callable, typename... T_Args>
        DEVICE_INLINE void operator()(T_Executor const& worker, T_Callable& functor, T_Args&&... args)
        {
            workerTeam::makeIndexSweep<math::CT::extentProd<FullRegionSize>::type::value>(worker)(
                [&](int32_t const linearIdx)
                {
                    NdVector<dim> const offset
                        = acclib::math::linearToNdCoords(FullRegionSize::toRuntimeVector(), linearIdx) - LeadingOffset::toRuntimeVector();
                    functor(worker, args(offset)...);
                });
        }
    };

    template<typename T_DataRegion>
    HOST_DEVICE_INLINE auto makeLockstepCellLoop()
    {
        return LockstepCellLoop<T_DataRegion>{};
    }

    template<typename T_DataRegion>
    HOST_DEVICE_INLINE auto makeLockstepCellLoop(T_DataRegion const&  )
    {
        return LockstepCellLoop<T_DataRegion>{};
    }

}
