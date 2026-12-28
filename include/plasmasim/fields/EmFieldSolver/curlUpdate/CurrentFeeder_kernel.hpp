
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/dimensions/TileDescription.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/mappings/threads/LockstepCellLoop.hpp>
#include <acclib/math/operation/Assign.hpp>
#include <acclib/memory/boxes/CachedAccessor.hpp>

#include <cstdint>

namespace plasmasim::fields::emSchemes
{
    struct KernelFeedCurrent
    {
        template<typename T_CurrentInterpolator, typename T_Tiling, typename T_Executor>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            typename ElectricField::FieldViewType electricField,
            typename MagneticField::FieldViewType magneticField,
            typename CurrentField::FieldViewType currentDensityField,
            T_CurrentInterpolator currentInterpolator,
            scalar_X const boostCoefficient,
            T_Tiling tiler) const
        {
            using BlockRegion = acclib::TileDescription<
                TileCellSize,
                typename T_CurrentInterpolator::LowerHalo,
                typename T_CurrentInterpolator::UpperHalo>;

            constexpr uint32_t cellsPerTile = acclib::math::CT::extentProd<TileCellSize>::type::value;

            auto cachedCurrent = CachedAccessor::create<0, typename CurrentField::FieldViewType::ValueType>(worker, BlockRegion());

            acclib::math::operation::Assign assign;
            NdVector<spatialDims> const block(tiler.getTileCellIndex(worker.blockDomainIndexND()));
            NdVector<spatialDims> const blockOriginCell = block * TilingDesc::TileCellSize::toRuntimeVector();

            auto currentBlock = currentDensityField.shift(blockOriginCell);

            auto collective = makeLockstepCellLoop<BlockRegion>();

            collective(worker, assign, cachedCurrent, currentBlock);

            worker.sync();

            workerTeam::makeIndexSweep<cellsPerTile>(worker)(
                [&](int32_t const linearIdx)
                {
                    NdVector<spatialDims> const tileCellCoord = acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), linearIdx);
                    NdVector<spatialDims> const cell(blockOriginCell + tileCellCoord);

                    currentInterpolator(electricField.shift(cell), magneticField.shift(cell), cachedCurrent.shift(tileCellCoord), boostCoefficient);
                });
        }
    };

}
