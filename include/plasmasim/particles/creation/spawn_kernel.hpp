
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/SpeciesBuffer.hpp"
#include "plasmasim/particles/ParticleFill_kernel.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"

#include <acclib/kernel/atomic.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/math/vector/Int.hpp>
#include <acclib/memory/Array.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

#include <iostream>

namespace plasmasim
{
    namespace particles
    {
        namespace creation
        {
            struct SpawnParticlesKernel
            {
                template<
                    typename T_Executor,
                    typename T_Tiling,
                    typename T_PtclBoxSource,
                    typename T_ParticleSpawner,
                    typename T_PtclBoxTarget>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    T_Tiling const& tiler,
                    T_PtclBoxSource sourcePtclBox,
                    T_ParticleSpawner particleSpawner,
                    IdCounter idCounter,
                    T_PtclBoxTarget targetPtclBox) const
                {
                    NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));

                    NdVector<spatialDims> const tilecellOffset = linearTileIdx * TileCellSize::toRuntimeVector();

                    using SourcePagePtr = typename T_PtclBoxSource::PagePtr;
                    using TargetPagePtr = typename T_PtclBoxTarget::PagePtr;

                    namespace particleOps = acclib::particles::operations;

                    constexpr cellLocalId_t maxParticlesInPage = T_PtclBoxSource::pageCapacity;

                    using PageArray = memory::Array<TargetPagePtr, 2>;

                    ACCLIB_SMEM(worker, targetPages, PageArray);

                    SourcePagePtr sourcePage(sourcePtclBox.getLastPage(linearTileIdx));

                    if(!sourcePage.isValid())
                        return;

                    auto particleLoop = workerTeam::makeIndexSweep<maxParticlesInPage>(worker);

                    particleSpawner.collectiveFillCache(worker, tilecellOffset);

                    auto particleSpawnerLane = workerTeam::makeWorkerVar<T_ParticleSpawner>(particleLoop);
                    NdVector<spatialDims> const localTileIdx(linearTileIdx - tiler.getGuardingTileCells());

                    particleLoop(
                        [&](uint32_t const idx, auto& destParticleSpawner)
                        {
                            destParticleSpawner = particleSpawner;

                            destParticleSpawner.init(worker, localTileIdx, idx);
                        },
                        particleSpawnerLane);

                    ACCLIB_SMEM(worker, newPageFillLvl, int);

                    auto pageMasters = workerTeam::makeIndexSweep<2>(worker);

                    auto numNewParticlesLane = workerTeam::makeWorkerVar<uint32_t>(particleLoop, 0u);
                    auto targetPtclIdLane = workerTeam::makeWorkerVar<int>(particleLoop, -1);

                    pageMasters(
                        [&](uint32_t const linearIdx)
                        {
                            if(linearIdx == 0)
                                newPageFillLvl = 0;
                            targetPages[linearIdx] = nullptr;
                        });

                    worker.sync();

                    while(sourcePage.isValid())
                    {
                        countSpawns(worker, particleLoop, sourcePage, particleSpawnerLane, numNewParticlesLane);

                        worker.sync();

                        while(claimTargetSlots(worker, particleLoop, newPageFillLvl, numNewParticlesLane, targetPtclIdLane))
                        {
                            worker.sync();

                            attachTargetPages<maxParticlesInPage>(
                                worker,
                                pageMasters,
                                targetPtclBox,
                                targetPages,
                                newPageFillLvl,
                                linearTileIdx);

                            worker.sync();

                            spawnIntoSlots<maxParticlesInPage>(
                                worker,
                                particleLoop,
                                idCounter,
                                sourcePage,
                                targetPages,
                                targetPtclIdLane,
                                numNewParticlesLane,
                                particleSpawnerLane);

                            worker.sync();

                            retireFullPage<maxParticlesInPage>(pageMasters, targetPages, newPageFillLvl);

                            worker.sync();
                        }

                        worker.sync();

                        sourcePage = sourcePtclBox.getPreviousPage(sourcePage);
                    }
                }

            private:
                template<
                    typename T_Executor,
                    typename T_ParticleLoop,
                    typename T_SourcePage,
                    typename T_SpawnerLane,
                    typename T_CountLane>
                DEVICE_INLINE static void countSpawns(
                    T_Executor const& worker,
                    T_ParticleLoop& particleLoop,
                    T_SourcePage& sourcePage,
                    T_SpawnerLane& particleSpawnerLane,
                    T_CountLane& numNewParticlesLane)
                {
                    particleLoop(
                        [&](uint32_t const idx, auto& particleSpawner, uint32_t& spawnCount)
                        {
                            auto const isOccupiedSlot = static_cast<bool>(sourcePage[idx][multiplicityTag_]);
                            spawnCount = 0u;
                            if(isOccupiedSlot)
                                spawnCount = particleSpawner.spawnCount(worker, *sourcePage, idx);
                        },
                        particleSpawnerLane,
                        numNewParticlesLane);
                }

                template<typename T_Executor, typename T_ParticleLoop, typename T_CountLane, typename T_SlotLane>
                DEVICE_INLINE static bool claimTargetSlots(
                    T_Executor const& worker,
                    T_ParticleLoop& particleLoop,
                    int& newPageFillLvl,
                    T_CountLane& numNewParticlesLane,
                    T_SlotLane& targetPtclIdLane)
                {
                    int const oldPageFillLvl = newPageFillLvl;

                    worker.sync();

                    particleLoop(
                        [&](uint32_t const idx, uint32_t const spawnCount, int& targetPtclId)
                        {
                            targetPtclId = -1;
                            if(spawnCount > 0u)
                                targetPtclId = kernel::concurrentIncrement(
                                    worker,
                                    &newPageFillLvl,
                                    ::alpaka::hierarchy::Threads{});
                        },
                        numNewParticlesLane,
                        targetPtclIdLane);

                    worker.sync();

                    return oldPageFillLvl != newPageFillLvl;
                }

                template<
                    cellLocalId_t T_pageCapacity,
                    typename T_Executor,
                    typename T_PageMasters,
                    typename T_PtclBoxTarget,
                    typename T_PageArray>
                DEVICE_INLINE static void attachTargetPages(
                    T_Executor const& worker,
                    T_PageMasters& pageMasters,
                    T_PtclBoxTarget& targetPtclBox,
                    T_PageArray& targetPages,
                    int const& newPageFillLvl,
                    NdVector<spatialDims> const& linearTileIdx)
                {
                    constexpr cellLocalId_t maxParticlesInPage = T_pageCapacity;
                    pageMasters(
                        [&](uint32_t const linearIdx)
                        {
                            uint32_t const numPagesRequired
                                = (newPageFillLvl + maxParticlesInPage - 1u) / maxParticlesInPage;
                            if(linearIdx < numPagesRequired && !targetPages[linearIdx].isValid())
                            {
                                targetPages[linearIdx] = targetPtclBox.getEmptyPage(worker);
                                targetPtclBox.setAsLastPage(worker, targetPages[linearIdx], linearTileIdx);
                            }
                        });
                }

                template<
                    cellLocalId_t T_pageCapacity,
                    typename T_Executor,
                    typename T_ParticleLoop,
                    typename T_SourcePage,
                    typename T_PageArray,
                    typename T_SlotLane,
                    typename T_CountLane,
                    typename T_SpawnerLane>
                DEVICE_INLINE static void spawnIntoSlots(
                    T_Executor const& worker,
                    T_ParticleLoop& particleLoop,
                    IdCounter& idCounter,
                    T_SourcePage& sourcePage,
                    T_PageArray& targetPages,
                    T_SlotLane& targetPtclIdLane,
                    T_CountLane& numNewParticlesLane,
                    T_SpawnerLane& particleSpawnerLane)
                {
                    constexpr cellLocalId_t maxParticlesInPage = T_pageCapacity;
                    particleLoop(
                        [&](uint32_t const idx, int& targetPtclId, uint32_t& spawnCount, auto& particleSpawner)
                        {
                            uint32_t targetPageIdx = 0;
                            if(targetPtclId >= maxParticlesInPage)
                            {
                                targetPageIdx = 1;
                                targetPtclId -= maxParticlesInPage;
                            }
                            if(0 <= targetPtclId)
                            {
                                auto originParticle = sourcePage[idx];
                                auto receivingParticle = targetPages[targetPageIdx][targetPtclId];

                                particleSpawner(worker, idCounter, originParticle, receivingParticle);

                                spawnCount -= 1;
                            }
                        },
                        targetPtclIdLane,
                        numNewParticlesLane,
                        particleSpawnerLane);
                }

                template<cellLocalId_t T_pageCapacity, typename T_PageMasters, typename T_PageArray>
                DEVICE_INLINE static void retireFullPage(
                    T_PageMasters& pageMasters,
                    T_PageArray& targetPages,
                    int& newPageFillLvl)
                {
                    constexpr cellLocalId_t maxParticlesInPage = T_pageCapacity;
                    pageMasters(
                        [&](uint32_t const linearIdx)
                        {
                            if(linearIdx == 0 && newPageFillLvl >= maxParticlesInPage)
                            {
                                newPageFillLvl -= maxParticlesInPage;
                                targetPages[0] = targetPages[1];
                                targetPages[1] = nullptr;
                            }
                        });
                }
            };

        }
    }
}
