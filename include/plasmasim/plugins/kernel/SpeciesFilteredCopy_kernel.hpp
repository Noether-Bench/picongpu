

#pragma once


#include "plasmasim/defines.hpp"

#include <acclib/kernel/atomic.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/particles/operations/DropAttributes.hpp>

namespace plasmasim
{
    struct SpeciesFilteredCopy
    {
        template<typename T_TargetParticle, typename T_SourceParticle, typename T_TagKey, typename T_RegionTag>
        DEVICE_INLINE static void storeWithDomainCell(
            T_TargetParticle ptclDest,
            T_SourceParticle ptclSrc,
            T_TagKey const domainCellIdxKey,
            T_RegionTag const tileOriginCells)
        {
            auto ptclDestNoDomainIdx = acclib::particles::operations::withoutAttributes<T_TagKey>(ptclDest);
            ptclDestNoDomainIdx = ptclSrc;
            NdVector<spatialDims> const particleCellCoord
                = acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), static_cast<int>(ptclSrc[cellInTile_]));
            ptclDest[domainCellIdxKey] = tileOriginCells + particleCellCoord;
        }

        template<
            typename T_DestPage,
            typename T_SrcView,
            typename T_Predicate,
            typename T_RegionTag,
            typename T_TagKey,
            typename T_Tiling,
            typename T_Executor,
            typename T_ParticlePredicate>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            int* counter,
            T_DestPage destPage,
            T_SrcView inputParticleBox,
            T_Predicate filter,
            T_RegionTag const domainOriginCells,
            T_TagKey const domainCellIdxKey,
            T_Tiling const tiler,
            T_ParticlePredicate ptclFilter) const
        {
            using SrcPagePtr = typename T_SrcView::PagePtr;

            constexpr uint32_t numParticlesPerPage = T_SrcView::pageCapacity;

            ACCLIB_SMEM(worker, srcPagePtr, SrcPagePtr);
            ACCLIB_SMEM(worker, sharedStoredCount, int);
            ACCLIB_SMEM(worker, globalOrigin, int);

            auto forEachParticleInPage = workerTeam::makeIndexSweep<numParticlesPerPage>(worker);

            auto storageSlotLane = workerTeam::makeWorkerVar<int>(forEachParticleInPage);

            NdVector<spatialDims> const tileGridIdx = tiler.getTileCellIndex(worker.blockDomainIndexND());
            NdVector<spatialDims> const localTileOriginCells(
                (tileGridIdx - tiler.getGuardingTileCells()) * tiler.getTileCellSize());

            filter.setTileCellPosition(localTileOriginCells);
            auto accPtclFilter = ptclFilter(worker, tileGridIdx - tiler.getGuardingTileCells());

            auto onlyLeader = workerTeam::makeLeader(worker);

            onlyLeader(
                [&]()
                {
                    sharedStoredCount = 0;
                    srcPagePtr = inputParticleBox.getFirstPage(tileGridIdx);
                });

            worker.sync();

            auto const claimSlot = [&](uint32_t const idx, int& storageSlot)
            {
                auto ptclSrc = (srcPagePtr[idx]);
                storageSlot = -1;
                if(ptclSrc[multiplicityTag_] == 1 && filter(ptclSrc))
                    if(accPtclFilter(worker, ptclSrc))
                        storageSlot = kernel::concurrentIncrement(worker, &sharedStoredCount, ::alpaka::hierarchy::Threads{});
            };

            while(srcPagePtr.isValid())
            {
                forEachParticleInPage(claimSlot, storageSlotLane);
                worker.sync();

                onlyLeader(
                    [&]()
                    {
                        globalOrigin
                            = alpaka::atomicAdd(worker.getAccelerator(), counter, sharedStoredCount, ::alpaka::hierarchy::Blocks{});
                        sharedStoredCount = 0;
                    });

                worker.sync();

                forEachParticleInPage(
                    [&](uint32_t const idx, int const storageSlot)
                    {
                        if(storageSlot != -1)
                            storeWithDomainCell(
                                destPage[globalOrigin + storageSlot],
                                srcPagePtr[idx],
                                domainCellIdxKey,
                                domainOriginCells + localTileOriginCells);
                    },
                    storageSlotLane);

                worker.sync();

                onlyLeader(
                    [&]()
                    {
                        srcPagePtr = inputParticleBox.getNextPage(srcPagePtr);
                    });
                worker.sync();
            }
        }
    };

}
