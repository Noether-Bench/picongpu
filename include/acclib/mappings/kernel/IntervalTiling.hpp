

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/mappings/kernel/TilerConcept.hpp"
#include "acclib/types.hpp"

#include <cstdint>

namespace acclib
{
    template<typename T_TilingDescription>
    class IntervalTiling;

    template<template<unsigned, class> class T_TilingDescription, unsigned T_spaceDim, typename T_TileSize>
    class IntervalTiling<T_TilingDescription<T_spaceDim, T_TileSize>>
        : public T_TilingDescription<T_spaceDim, T_TileSize>
    {
    public:
        using BaseDescription = T_TilingDescription<T_spaceDim, T_TileSize>;

        using TileCellSize = typename BaseDescription::TileCellSize;

        HOST_INLINE IntervalTiling(
            BaseDescription base,
            NdVector<T_spaceDim> const& firstTileCell,
            NdVector<T_spaceDim> const& numTileCells)
            : BaseDescription(base)
            , firstTileCell(firstTileCell)
            , numTileCells(numTileCells)
        {
        }

        IntervalTiling(IntervalTiling const&) = default;

        HOST_INLINE NdVector<T_spaceDim> launchGridExtent() const
        {
            return numTileCells;
        }

        HOST_DEVICE_INLINE NdVector<T_spaceDim> getTileCellIndex(NdVector<T_spaceDim> const& blockIdx) const
        {
            return firstTileCell + blockIdx;
        }

    private:
        NdVector<T_spaceDim> const firstTileCell;

        NdVector<T_spaceDim> const numTileCells;
    };

    template<unsigned T_spaceDim>
    struct IntervalTilerFactory
    {
        IntervalTilerFactory(NdVector<T_spaceDim> const& firstTileCell, NdVector<T_spaceDim> const& numTileCells)
            : firstTileCell(firstTileCell)
            , numTileCells(numTileCells)
        {
        }

        template<typename T_TilingDescription>
        HOST_INLINE auto operator()(T_TilingDescription tilingDescription) const
        {
            return IntervalTiling<T_TilingDescription>{tilingDescription, firstTileCell, numTileCells};
        }

        NdVector<T_spaceDim> const firstTileCell;

        NdVector<T_spaceDim> const numTileCells;
    };

    template<typename T_TilingDescription, unsigned T_spaceDim>
    HOST_INLINE auto makeIntervalTiler(
        T_TilingDescription tilingDescription,
        NdVector<T_spaceDim> const& firstTileCell,
        NdVector<T_spaceDim> const& numTileCells)
    {
        return IntervalTilerFactory<T_spaceDim>{firstTileCell, numTileCells}(tilingDescription);
    }

}
