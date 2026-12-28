
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/workerTeam.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>

namespace plasmasim
{
    using namespace acclib;

    struct KernelParticleDetector
    {
        template<typename T_ParticleRef, typename T_CellVec, typename T_ExtentVec>
        HOST_DEVICE_INLINE static bool isInLocalRange(
            T_ParticleRef& particle,
            T_CellVec const& tileCellOrigin,
            T_ExtentVec const& tileCellExtent,
            acclib::NdVector<spatialDims> const& localRangeBegin,
            acclib::NdVector<spatialDims> const& localCellHi)
        {
            auto const cellInTileCell
                = acclib::math::linearToNdCoords(tileCellExtent, static_cast<int>(particle[cellInTile_]));
            auto const particleCellCoord = tileCellOrigin + cellInTileCell;
            bool insideLocalRange = true;
            for(uint32_t d = 0; d < spatialDims && insideLocalRange; d++)
                insideLocalRange = (particleCellCoord[d] >= localRangeBegin[d]) && (particleCellCoord[d] < localCellHi[d]);
            return insideLocalRange;
        }

        template<
            typename T_ParticleStore,
            typename T_DetectorFunctor,
            typename T_Tiler,
            typename T_Executor,
            typename T_Predicate>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_ParticleStore speciesBox,
            T_DetectorFunctor detectorFunctor,
            T_Tiler tiler,
            acclib::NdVector<spatialDims> localRangeBegin,
            acclib::NdVector<spatialDims> localCellHi,
            T_Predicate filter) const
        {
            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));

            auto particleLoop = acclib::particles::algorithm::acc::makeIndexSweep(worker, speciesBox, linearTileIdx);

            if(!particleLoop.hasPtcls())
                return;

            NdVector<spatialDims> const localTileIdx(linearTileIdx - tiler.getGuardingTileCells());
            auto const tileCellExtent = TileCellSize::toRuntimeVector();

            auto accSelector = filter(worker, localTileIdx);
            auto const tileCellOriginNoGuard = localTileIdx * tileCellExtent;

            particleLoop(
                [&accSelector, &tileCellOriginNoGuard, &tileCellExtent, &localRangeBegin, &localCellHi, &detectorFunctor](
                    auto const& laneExecutor,
                    auto& particle)
                {
                    if(accSelector(laneExecutor, particle)
                       && isInLocalRange(particle, tileCellOriginNoGuard, tileCellExtent, localRangeBegin, localCellHi))
                        detectorFunctor(laneExecutor, particle);
                });
        }
    };

}
