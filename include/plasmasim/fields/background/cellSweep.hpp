
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/mappings/kernel/TilingDescription.hpp>
#include <acclib/mappings/simulation/GridPartition.hpp>

namespace plasmasim
{
    namespace cellSweep
    {
        struct KernelCellSweep
        {
            template<
                typename T_CellOp,
                typename T_ValueSource,
                typename T_CellBox,
                typename T_Tiling,
                typename T_Executor>
            DEVICE_INLINE void operator()(
                T_Executor const& worker,
                T_CellBox field,
                T_CellOp cellOp,
                T_ValueSource valueSource,
                NdVector<spatialDims> const subdomainStart,
                uint32_t const currentStep,
                T_Tiling tiler) const
            {
                constexpr uint32_t cellsPerTileCell = acclib::math::CT::extentProd<TileCellSize>::type::value;

                NdVector<spatialDims> const block(tiler.getTileCellIndex(worker.blockDomainIndexND()));
                NdVector<spatialDims> const blockOriginCell = block * TileCellSize::toRuntimeVector();
                NdVector<spatialDims> const guardCellExtent = tiler.getGuardingTileCells() * TileCellSize::toRuntimeVector();

                workerTeam::makeIndexSweep<cellsPerTileCell>(worker)(
                    [&](int32_t const linearIdx)
                    {
                        NdVector<spatialDims> const tileCellCoord = acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), linearIdx);

                        cellOp(
                            worker,
                            field(blockOriginCell + tileCellCoord),
                            valueSource(blockOriginCell + tileCellCoord + subdomainStart - guardCellExtent, currentStep));
                    });
            }
        };

        template<uint32_t T_Region>
        class CellSweep
        {
        private:
            TilingDesc m_cellLayout;

        public:
            CellSweep(TilingDesc const cellSetup) : m_cellLayout(cellSetup)
            {
            }

            template<typename T_GridQuantity, typename T_CellOp, typename T_ValueSource>
            void operator()(T_GridQuantity field, T_CellOp cellOp, T_ValueSource valueSource, uint32_t const currentStep)
                const
            {
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                NdVector<spatialDims> subdomainStart(gridPartition.getLocalRegion().offset);
                uint32_t const slideCount = WindowSlider::sharedInstance().readSlidesDone(currentStep);

                subdomainStart.y() += slideCount * gridPartition.getLocalRegion().size.y();

                auto const tiler = makeAreaTiler<T_Region>(m_cellLayout);

                ACCLIB_LOCKSTEP_KERNEL(KernelCellSweep{})
                    .config(tiler.launchGridExtent(), TileCellSize{})(
                        field->getDeviceView(),
                        cellOp,
                        valueSource,
                        subdomainStart,
                        currentStep,
                        tiler);
            }
        };

    }
}
