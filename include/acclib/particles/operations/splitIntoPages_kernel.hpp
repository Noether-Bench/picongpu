

#pragma once

#include "acclib/kernel/atomic.hpp"
#include "acclib/workerTeam.hpp"
#include "acclib/math/Vector.hpp"
#include "acclib/memory/Array.hpp"
#include "acclib/memory/shared/Allocate.hpp"
#include "acclib/particles/page_types.hpp"
#include "acclib/traits/WorkerCountOf.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace particles
    {
        namespace operations
        {
            namespace detail
            {
                struct KernelSplitIntoListOfPages
                {
                    template<
                        typename T_TallyBox,
                        typename T_DestView,
                        typename T_SrcPage,
                        typename T_RegionTag,
                        typename T_TagKey,
                        typename T_CellGeometry,
                        typename T_Executor>
                    DEVICE_INLINE void operator()(
                        T_Executor const& worker,
                        T_TallyBox counter,
                        T_DestView outBox,
                        T_SrcPage srcPage,
                        int const srcEntryLimit,
                        T_RegionTag const localToGlobalCellOffset,
                        T_TagKey const domainCellIdxKey,
                        T_CellGeometry const cellGeometry) const
                    {
                        using namespace acclib::particles::operations;

                        using SourcePageType = T_SrcPage;
                        using TargetPageType = typename T_DestView::PageType;
                        using DestPagePtr = typename T_DestView::PagePtr;
                        using TileCellSize = typename T_CellGeometry::TileCellSize;

                        constexpr uint32_t dimCount = T_DestView::Dim;
                        constexpr uint32_t particlesPerPage = T_DestView::pageCapacity;

                        ACCLIB_SMEM(worker, destPagePtr, memory::Array<DestPagePtr, particlesPerPage>);
                        ACCLIB_SMEM(worker, sharedLinearTileCellIds, memory::Array<int, particlesPerPage>);
                        ACCLIB_SMEM(worker, sharedSrcEntryBase, int);

                        NdVector<dimCount> const guardTiles(cellGeometry.getGuardingTileCells());
                        NdVector<dimCount> const numTiles(cellGeometry.getGridTileCells() - guardTiles * 2);
                        NdVector<dimCount> const tileShape(TileCellSize::toRuntimeVector());

                        auto onlyLeader = workerTeam::makeLeader(worker);

                        auto const claimSourceEntries = [&]()
                        {
                            sharedSrcEntryBase = alpaka::atomicAdd(
                                worker.getAccelerator(),
                                &(counter[0]),
                                particlesPerPage,
                                ::alpaka::hierarchy::Blocks{});
                        };

                        onlyLeader(claimSourceEntries);

                        worker.sync();

                        auto particleLoop = workerTeam::makeIndexSweep<particlesPerPage>(worker);

                        auto srcEntryIdxLane = workerTeam::makeWorkerVar<int>(particleLoop);
                        auto slotHoldsParticleLane = workerTeam::makeWorkerVar<bool>(particleLoop);
                        auto linearCellInTileLane = workerTeam::makeWorkerVar<cellLocalId_t>(particleLoop, INVALID_LOCAL_INDEX);
                        auto linearParticlesTileCellLane = workerTeam::makeWorkerVar<int>(particleLoop, -1);

                        auto particlesTileCellLane = particleLoop(
                            [&](uint32_t const idx,
                                int& srcEntryIdx,
                                bool& slotHoldsParticle,
                                auto& linearCellInTile,
                                int& linearParticlesTileCell) -> NdVector<dimCount>
                            {
                                destPagePtr[idx] = DestPagePtr{};
                                sharedLinearTileCellIds[idx] = -1;

                                srcEntryIdx = sharedSrcEntryBase + idx;
                                slotHoldsParticle = srcEntryIdx < srcEntryLimit;

                                NdVector<dimCount> particlesTileCellIdx;
                                if(slotHoldsParticle)
                                {
                                    NdVector<dimCount> const ptclCellInDomain
                                        = srcPage[srcEntryIdx][domainCellIdxKey] - localToGlobalCellOffset;
                                    particlesTileCellIdx = ptclCellInDomain / tileShape;
                                    linearParticlesTileCell = math::linearize(numTiles, particlesTileCellIdx);
                                    sharedLinearTileCellIds[idx] = linearParticlesTileCell;
                                    NdVector<dimCount> const cellInTile(ptclCellInDomain - particlesTileCellIdx * tileShape);
                                    linearCellInTile = math::linearize(tileShape, cellInTile);
                                }
                                return particlesTileCellIdx;
                            },
                            srcEntryIdxLane,
                            slotHoldsParticleLane,
                            linearCellInTileLane,
                            linearParticlesTileCellLane);

                        worker.sync();

                        auto const firstSlotOfGroup = [&](int const slotIdx, int const linearTileCell)
                        {
                            int groupStartIdx = slotIdx - 1;
                            while(groupStartIdx >= 0)
                            {
                                if(linearTileCell != sharedLinearTileCellIds[groupStartIdx])
                                    break;

                                --groupStartIdx;
                            }
                            return groupStartIdx + 1;
                        };

                        auto const openTileCellPage = [&](uint32_t const slotIdx, NdVector<dimCount> const& tileCellIdx)
                        {
                            kernel::concurrentIncrement(worker, &(counter[2]), ::alpaka::hierarchy::Blocks{});
                            DestPagePtr scratchPage = outBox.getEmptyPage(worker);
                            destPagePtr[slotIdx] = scratchPage;
                            outBox.setAsFirstPage(worker, scratchPage, tileCellIdx + guardTiles);
                        };

                        auto leaderIdxLane = particleLoop(
                            [&](uint32_t const idx,
                                bool const slotHoldsParticle,
                                int const linearParticlesTileCell,
                                auto const& particlesTileCell) -> int
                            {
                                int groupStartIdx = static_cast<int>(idx) - 1;
                                if(slotHoldsParticle)
                                {
                                    groupStartIdx = firstSlotOfGroup(static_cast<int>(idx), linearParticlesTileCell);
                                    if(groupStartIdx == static_cast<int32_t>(idx))
                                        openTileCellPage(idx, particlesTileCell);
                                }
                                return groupStartIdx;
                            },
                            slotHoldsParticleLane,
                            linearParticlesTileCellLane,
                            particlesTileCellLane);

                        worker.sync();

                        particleLoop(
                            [&](uint32_t const idx,
                                bool const slotHoldsParticle,
                                auto const leaderIdx,
                                int const srcEntryIdx,
                                auto const linearCellInTile)
                            {
                                if(slotHoldsParticle)
                                {
                                    auto ptclDest = destPagePtr[leaderIdx][idx];
                                    auto ptclDestPartial = withoutAttributes<mp_list<cellInTile, multiplicityTag>>(ptclDest);

                                    ptclDestPartial = srcPage[srcEntryIdx];
                                    ptclDest[cellInTile_] = linearCellInTile;
                                    ptclDest[multiplicityTag_] = 1;
                                    kernel::concurrentIncrement(worker, &(counter[1]), ::alpaka::hierarchy::Blocks{});
                                }
                            },
                            slotHoldsParticleLane,
                            leaderIdxLane,
                            srcEntryIdxLane,
                            linearCellInTileLane);
                    }
                };
            }

            template<
                typename T_LogVerbosity,
                typename T_ProducedSpecies,
                typename T_SrcPage,
                typename T_RegionTag,
                typename T_TagKey,
                typename T_CellGeometry>
            HOST_INLINE void splitIntoListOfPages(
                T_ProducedSpecies& outParticleGroup,
                T_SrcPage srcPage,
                uint32_t numPtcls,
                T_RegionTag const& localToGlobalCellOffset,
                T_TagKey const domainCellIdxKey,
                T_CellGeometry const& cellGeometry,
                T_LogVerbosity const& levelSet = T_LogVerbosity())
            {
                GridStore<uint32_t, AXES1> countBuffer(NdVector<AXES1>(3));

                uint32_t currentChunkSize = numPtcls;

                constexpr uint32_t pageCapacity = T_SrcPage::pageCapacity;

                ACCLIB_LOCKSTEP_KERNEL(detail::KernelSplitIntoListOfPages{})
                    .template config<pageCapacity>(alpaka::core::divCeil(currentChunkSize, pageCapacity))(
                        countBuffer.getDeviceStore().getAccessor(),
                        outParticleGroup.getDevicePtclBox(),
                        srcPage,
                        static_cast<int>(numPtcls),
                        localToGlobalCellOffset,
                        domainCellIdxKey,
                        cellGeometry);
                outParticleGroup.compactAllHoles();


                countBuffer.downloadToHost();
                log(levelSet, "wait for last processed chunk: %1%") % T_SrcPage::getName();

                eventHub::currentTransactionEvent().awaitTaskDone();

                log(levelSet, "used frames to load particles: %1%") % countBuffer.getHostStore().getAccessor()[2];

                if(static_cast<uint64_t>(countBuffer.getHostStore().getAccessor()[1]) != numPtcls)
                {
                    log(levelSet, "error load species | counter is %1% but should %2%")
                        % countBuffer.getHostStore().getAccessor()[1] % numPtcls;
                    throw std::runtime_error("Failed to load expected number of particles to GPU.");
                }
            }

        }
    }
}
