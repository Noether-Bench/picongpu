
#pragma once

#include "acclib/fields/tasks/FieldTaskBuilder.hpp"
#include "acclib/workerTeam.hpp"
#include "acclib/mappings/kernel/ExchangeTiling.hpp"
#include "acclib/mappings/kernel/TilingDescription.hpp"
#include "acclib/math/Vector.hpp"
#include "acclib/traits/WorkerCountOf.hpp"
#include "acclib/types.hpp"

#include <boost/core/ignore_unused.hpp>

namespace acclib
{
    namespace fields
    {
        namespace operations
        {
            struct BorderAccumulateKernel
            {
                template<
                    typename T_DestView,
                    typename T_ExchangeView,
                    typename T_Extent,
                    typename T_Tiling,
                    typename T_Executor>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    T_DestView outBox,
                    T_ExchangeView const& exchangeView,
                    T_Extent const& exchangeShape,
                    T_Extent const& direction,
                    T_Tiling const& tiler) const
                {
                    using TileCellSize = typename T_Tiling::TileCellSize;

                    constexpr uint32_t layerThickness = acclib::math::CT::extentProd<TileCellSize>::type::value;
                    ACCLIB_CONSTEXPR_CAPTURE uint32_t dim = T_Tiling::Dim;

                    NdVector<dim> const blockOriginCell(
                        tiler.getTileCellIndex(NdVector<dim>(worker.blockDomainIndexND())) * TileCellSize::toRuntimeVector());

                    NdVector<dim> sourceShift(tiler.getTileCellIndex(NdVector<dim>()) * TileCellSize::toRuntimeVector());

                    auto const numGuardTileCells = tiler.getGuardingTileCells();
                    NdVector<dim> const tileCellExtent = TileCellSize::toRuntimeVector();
                    NdVector<dim> const guardWidthCells(numGuardTileCells * tileCellExtent);

                    workerTeam::makeIndexSweep<layerThickness>(worker)(
                        [&](int32_t const linearIdx)
                        {
                            NdVector<dim> const tileCellCoord = acclib::math::linearToNdCoords(tileCellExtent, linearIdx);
                            NdVector<dim> dstCellIndex(blockOriginCell + tileCellCoord);
                            NdVector<dim> srcCellIndex(dstCellIndex - sourceShift);

                            NdVector<dim> tileOffsetInGuard((srcCellIndex / tileCellExtent) * tileCellExtent);

                            if(mapToExchangeCells(
                                   tileOffsetInGuard,
                                   tileCellCoord,
                                   guardWidthCells,
                                   exchangeShape,
                                   direction,
                                   srcCellIndex,
                                   dstCellIndex))
                                outBox(dstCellIndex) += exchangeView(srcCellIndex);
                        });
                }

                template<uint32_t T_spaceDim, typename T_Extent>
                DEVICE_INLINE static bool mapToExchangeCells(
                    NdVector<T_spaceDim> const& tileOffsetInGuard,
                    NdVector<T_spaceDim> const& tileCellCoord,
                    NdVector<T_spaceDim> const& guardWidthCells,
                    T_Extent const& exchangeShape,
                    T_Extent const& direction,
                    NdVector<T_spaceDim>& srcCellIndex,
                    NdVector<T_spaceDim>& dstCellIndex)
                {
                    for(uint32_t d = 0; d < T_spaceDim; ++d)
                    {
                        if(direction[d] == 1)
                        {
                            srcCellIndex[d] -= guardWidthCells[d] - exchangeShape[d];
                            dstCellIndex[d] -= guardWidthCells[d];
                        }
                        else if(direction[d] == -1)
                            dstCellIndex[d] += guardWidthCells[d];
                    }

                    bool accumulateCell = true;
                    for(uint32_t d = 0; d < T_spaceDim; ++d)
                    {
                        int const posInGuard = tileOffsetInGuard[d] + tileCellCoord[d];
                        if(direction[d] == 1 && posInGuard < guardWidthCells[d] - exchangeShape[d])
                            accumulateCell = false;
                        else if(direction[d] == -1 && posInGuard >= exchangeShape[d])
                            accumulateCell = false;
                    }
                    return accumulateCell;
                }
            };

            struct BorderAccumulate
            {
                template<typename T_OutBuffer, typename T_TileSize>
                void operator()(
                    T_OutBuffer& outBuffer,
                    T_TileSize const& tileCellSize,
                    uint32_t const exchangeMode) const
                {
                    boost::ignore_unused(tileCellSize);

                    using TileCellSize = T_TileSize;

                    constexpr uint32_t dim = T_TileSize::dim;

                    using TilingDesc = TilingDescription<dim, TileCellSize>;

                    auto const numGuardTileCells = outBuffer.getCellLayout().guardExtentND() / TileCellSize::toRuntimeVector();

                    TilingDesc const tilingDesc(outBuffer.getCellLayout().totalExtentND(), numGuardTileCells);

                    ExchangeTiling<GHOST_REGION, TilingDesc> tiler(tilingDesc, exchangeMode);

                    NdVector<dim> const direction = Mask::getNeighbourOffsets<dim>(tiler.getExchangeDirection());

                    ACCLIB_LOCKSTEP_KERNEL(BorderAccumulateKernel{})
                        .config(tiler.launchGridExtent(), TileCellSize{})(
                            outBuffer.getDeviceStore().getAccessor(),
                            outBuffer.getInLink(exchangeMode).getDeviceStore().getAccessor(),
                            outBuffer.getInLink(exchangeMode).getDeviceStore().maxExtentND(),
                            direction,
                            tiler);
                }
            };

        }
    }
}
