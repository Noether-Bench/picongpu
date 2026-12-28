

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/mappings/kernel/AreaTiling.hpp"
#include "acclib/mappings/kernel/IntervalTiling.hpp"
#include "acclib/mappings/kernel/StepIntervalTiling.hpp"
#include "acclib/mappings/kernel/StepTiling.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_BaseTilerFactory, uint32_t T_step>
    struct StepTilerFactory
    {
        StepTilerFactory(T_BaseTilerFactory const& parentFactory);

        template<typename T_TilingDescription>
        HOST_INLINE auto operator()(T_TilingDescription tilingDescription) const;
    };

    template<uint32_t T_region, uint32_t T_step>
    struct StepTilerFactory<AreaTilerFactory<T_region>, T_step>
    {
        StepTilerFactory(AreaTilerFactory<T_region> const&)
        {
        }

        template<typename T_TilingDescription>
        HOST_INLINE auto operator()(T_TilingDescription tilingDescription) const
        {
            return makeStepAreaTiler<T_region, T_step>(tilingDescription);
        }
    };

    template<uint32_t T_spaceDim, uint32_t T_step>
    struct StepTilerFactory<IntervalTilerFactory<T_spaceDim>, T_step>
    {
        StepTilerFactory(IntervalTilerFactory<T_spaceDim> const& factory)
            : firstTileCell(factory.firstTileCell)
            , numTileCells(factory.numTileCells)
        {
        }

        template<typename T_TilingDescription>
        HOST_INLINE auto operator()(T_TilingDescription tilingDescription) const
        {
            return makeStepIntervalTiler<T_step>(tilingDescription, firstTileCell, numTileCells);
        }

    private:
        NdVector<T_spaceDim> const firstTileCell;

        NdVector<T_spaceDim> const numTileCells;
    };

}
