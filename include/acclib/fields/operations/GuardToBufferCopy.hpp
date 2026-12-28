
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
            struct GuardToBufferCopyKernel
            {
                template<
                    typename T_ExchangeView,
                    typename T_SrcView,
                    typename T_Extent,
                    typename T_Tiling,
                    typename T_Executor>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    T_ExchangeView exchangeView,
                    T_SrcView const& inputParticleBox,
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
                    auto const tileSizeCells = TileCellSize::toRuntimeVector();

                    NdVector<dim> copyStart;
                    for(uint32_t d = 0; d < dim; ++d)
                        copyStart[d] = numGuardTileCells[d] * tileSizeCells[d] - exchangeShape[d];

                    workerTeam::makeIndexSweep<layerThickness>(worker)(
                        [&](int32_t const linearIdx)
                        {
                            NdVector<dim> const tileCellCoord = acclib::math::linearToNdCoords(tileSizeCells, linearIdx);

                            NdVector<T_Tiling::Dim> const srcCellIndex(blockOriginCell + tileCellCoord);
                            NdVector<dim> dstCellIndex(srcCellIndex - sourceShift);

                            NdVector<dim> tileOffsetInGuard((dstCellIndex / tileSizeCells) * tileSizeCells);

                            bool duplicateValue = true;
                            for(uint32_t d = 0; d < dim; ++d)
                            {
                                int const posInGuard = tileOffsetInGuard[d] + tileCellCoord[d];
                                if((direction[d] == -1 && posInGuard < copyStart[d])
                                   || (direction[d] == 1 && posInGuard >= exchangeShape[d]))
                                    duplicateValue = false;
                            }

                            for(uint32_t d = 0; d < dim; ++d)
                                if(direction[d] == -1)
                                    dstCellIndex[d] -= copyStart[d];

                            if(duplicateValue)
                                exchangeView(dstCellIndex) = inputParticleBox(srcCellIndex);
                        });
                }
            };

            struct GuardToBufferCopy
            {
                template<typename T_InBuffer, typename T_TileSize>
                void operator()(
                    T_InBuffer& sourceBuffer,
                    T_TileSize const& tileCellSize,
                    uint32_t const exchangeMode) const
                {
                    boost::ignore_unused(tileCellSize);

                    using TileCellSize = T_TileSize;

                    constexpr uint32_t dim = T_TileSize::dim;

                    using TilingDesc = TilingDescription<dim, TileCellSize>;

                    auto const numGuardTileCells = sourceBuffer.getCellLayout().guardExtentND() / TileCellSize::toRuntimeVector();

                    TilingDesc const tilingDesc(sourceBuffer.getCellLayout().totalExtentND(), numGuardTileCells);

                    ExchangeTiling<GHOST_REGION, TilingDesc> tiler(tilingDesc, exchangeMode);

                    NdVector<dim> const direction = Mask::getNeighbourOffsets<dim>(tiler.getExchangeDirection());

                    ACCLIB_LOCKSTEP_KERNEL(GuardToBufferCopyKernel{})
                        .config(tiler.launchGridExtent(), TileCellSize{})(
                            sourceBuffer.getOutLink(exchangeMode).getDeviceStore().getAccessor(),
                            sourceBuffer.getDeviceStore().getAccessor(),
                            sourceBuffer.getOutLink(exchangeMode).getDeviceStore().maxExtentND(),
                            direction,
                            tiler);
                }
            };

        }
    }
}
