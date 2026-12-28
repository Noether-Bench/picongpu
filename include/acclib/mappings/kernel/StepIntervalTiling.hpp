

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/mappings/kernel/TilerConcept.hpp"
#include "acclib/types.hpp"

#include <cstdint>

namespace acclib
{
    template<typename T_TilingDescription, uint32_t T_step>
    class StepIntervalTiling;

    template<
        template<unsigned, class> class T_TilingDescription,
        unsigned T_spaceDim,
        typename T_TileSize,
        uint32_t T_step>
    class StepIntervalTiling<T_TilingDescription<T_spaceDim, T_TileSize>, T_step>
        : public T_TilingDescription<T_spaceDim, T_TileSize>
    {
    public:
        using BaseDescription = T_TilingDescription<T_spaceDim, T_TileSize>;

        using TileCellSize = typename BaseDescription::TileCellSize;

        static constexpr uint32_t dim = T_spaceDim;

        static constexpr uint32_t stride = T_step;

        HOST_INLINE StepIntervalTiling(
            BaseDescription base,
            NdVector<dim> const& firstTileCell,
            NdVector<dim> const& numTileCells)
            : BaseDescription(base)
            , firstTileCell(firstTileCell)
            , numTileCells(numTileCells)
            , offset(NdVector<dim>::create(0))
        {
        }

        StepIntervalTiling(StepIntervalTiling const&) = default;

        HOST_INLINE NdVector<dim> launchGridExtent() const
        {
            return (numTileCells - offset + stride - 1) / stride;
        }

        HOST_DEVICE_INLINE NdVector<dim> getTileCellIndex(NdVector<dim> const& blockIdx) const
        {
            return firstTileCell + offset + blockIdx * stride;
        }

        HOST_DEVICE_INLINE NdVector<dim> getOffset() const
        {
            return offset;
        }

        HOST_DEVICE_INLINE void assignOffset(NdVector<dim> const nextOffset)
        {
            offset = nextOffset;
        }

        bool next()
        {
            int flatOffset = acclib::math::linearize(NdVector<dim>::create(stride), offset);
            flatOffset++;
            offset = acclib::math::linearToNdCoords(NdVector<dim>::create(stride), flatOffset);
            if(flatOffset >= NdVector<dim>::create(stride).componentProduct())
                return false;
            if(launchGridExtent().componentProduct() == 0)
                return next();
            return true;
        }

    private:
        NdVector<T_spaceDim> const firstTileCell;

        NdVector<T_spaceDim> const numTileCells;

        NdVector<T_spaceDim> offset;
    };

    template<unsigned T_spaceDim, uint32_t T_step>
    struct StepIntervalTilerFactory
    {
        StepIntervalTilerFactory(NdVector<T_spaceDim> const& firstTileCell, NdVector<T_spaceDim> const& numTileCells)
            : firstTileCell(firstTileCell)
            , numTileCells(numTileCells)
        {
        }

        template<typename T_TilingDescription>
        HOST_INLINE auto operator()(T_TilingDescription tilingDescription) const
        {
            return StepIntervalTiling<T_TilingDescription, T_step>{
                tilingDescription,
                firstTileCell,
                numTileCells};
        }

        NdVector<T_spaceDim> const firstTileCell;

        NdVector<T_spaceDim> const numTileCells;
    };

    template<uint32_t T_step, typename T_TilingDescription, unsigned T_spaceDim>
    HOST_INLINE auto makeStepIntervalTiler(
        T_TilingDescription tilingDescription,
        NdVector<T_spaceDim> const& firstTileCell,
        NdVector<T_spaceDim> const& numTileCells)
    {
        return StepIntervalTilerFactory<T_spaceDim, T_step>{firstTileCell, numTileCells}(tilingDescription);
    }

}
