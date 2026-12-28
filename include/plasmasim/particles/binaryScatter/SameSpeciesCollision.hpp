
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/binaryScatter/detail/ScatterContext.hpp"
#include "plasmasim/particles/binaryScatter/detail/CellParticleList.hpp"
#include "plasmasim/particles/binaryScatter/detail/estimateCellDensity.hpp"
#include "plasmasim/particles/binaryScatter/collisionFieldIds.hpp"

#include <acclib/workerTeam.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/Reduce.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>
#include <acclib/random/PrngProvider.hpp>
#include <acclib/random/distributions/Uniform.hpp>

#include <cstddef>
#include <cstdio>

namespace plasmasim::particles::binaryScatter
{
    template<bool useScreenDistance>
    struct SameSpeciesCollision
    {
        HOST_INLINE SameSpeciesCollision()
        {
            if constexpr(useScreenDistance)
            {
                constexpr uint32_t slot = screeningSlotId;
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto field = dc.get<FieldScratch>(FieldScratch::getSimDataId(slot));
                shieldRadiusSq = field->getGridStorage().getDeviceStore().getAccessor();
            }
        }

    private:
        ACCLIB_ALIGN(shieldRadiusSq, FieldScratch::FieldViewType);

        DEVICE_INLINE static uint32_t repeatFactor(uint32_t const countAll, uint32_t const pairIdx)
        {
            bool const sharesParticle = countAll % 2u != 0u;
            bool const isEdgePair = pairIdx == 0u || pairIdx == countAll / 2u;
            return sharesParticle && isEdgePair ? 2u : 1u;
        }

    public:
        template<
            typename T_PtclBox,
            typename T_Tiling,
            typename T_Executor,
            typename T_AllocHandle,
            typename T_RandomHandle,
            typename T_SrcScatterFunctor,
            typename T_Predicate,
            typename T_AccumCoulombLogBox,
            typename T_AccumScreenParamBox,
            typename T_CollisionCountBox>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_PtclBox pb,
            T_Tiling const tiler,
            T_AllocHandle dynamicHeap,
            T_RandomHandle randomHandle,
            T_SrcScatterFunctor const srcScatterFunctor,
            T_Predicate filter,
            T_AccumCoulombLogBox accumCoulombLogBox,
            T_AccumScreenParamBox accumScreenParamBox,
            T_CollisionCountBox collisionCountBox) const
        {
            using namespace acclib::particles::operations;

            constexpr uint32_t numCellsPerTile = acclib::math::CT::extentProd<TileCellSize>::type::value;

            ACCLIB_SMEM(worker, perCellCount, memory::Array<uint32_t, numCellsPerTile>);
            ACCLIB_SMEM(worker, cellPtclLists, detail::CellParticleList<T_PtclBox, numCellsPerTile>);
            ACCLIB_SMEM(worker, perCellDensity, memory::Array<scalar_X, numCellsPerTile>);

            constexpr bool ifMeanLog = !std::is_same<T_AccumCoulombLogBox, std::nullptr_t>::value;
            constexpr bool ifMeanScreenParam = !std::is_same<T_AccumScreenParamBox, std::nullptr_t>::value;
            constexpr bool ifCountCollisions = !std::is_same<T_CollisionCountBox, std::nullptr_t>::value;
            constexpr bool ifDiagnostic = ifMeanLog && ifMeanScreenParam && ifCountCollisions;
            NdVector<spatialDims> const linearTileIdx = tiler.getTileCellIndex(worker.blockDomainIndexND());

            auto& tileCell = pb.getTileCell(linearTileIdx);
            uint32_t numPtcls = tileCell.getParticleTotal();

            if(numPtcls <= 1u)
                return;

            NdVector<spatialDims> const localTileOffset = linearTileIdx - tiler.getGuardingTileCells();
            auto randomOffset = NdVector<spatialDims>::create(0);
            randomOffset.x() = worker.workerOrdinal();
            auto numRandomStatesPerTile = NdVector<spatialDims>::create(1);
            numRandomStatesPerTile.x() = numPageSlots;
            randomHandle.init(localTileOffset * numRandomStatesPerTile + randomOffset);

            auto accSelector = filter(worker, localTileOffset);

            auto cellLoop = workerTeam::makeIndexSweep<numCellsPerTile>(worker);

            buildCellLists(worker, cellLoop, pb, linearTileIdx, accSelector, dynamicHeap, perCellCount, cellPtclLists);

            using PagePtr = typename T_PtclBox::PagePtr;
            detail::estimateCellDensity<PagePtr>(worker, cellLoop, cellPtclLists, accSelector, perCellDensity);

            worker.sync();

            shuffleCellLists(worker, cellLoop, cellPtclLists, randomHandle);

            auto scatterFunctorLane = cellLoop(
                [&](int32_t const idx)
                {
                    auto ptclAccess = cellPtclLists.getCellView(idx);
                    uint32_t const countAll = ptclAccess.size();
                    uint32_t candidateCount = countAll - 1u + countAll % 2u;
                    auto scatterFunctor = srcScatterFunctor(
                        worker,
                        localTileOffset,
                        perCellDensity[idx],
                        perCellDensity[idx],
                        candidateCount);
                    if(countAll >= 2u)
                    {
                        if constexpr(useScreenDistance)
                        {
                            auto const tileWindowScreening = shieldRadiusSq.shift(linearTileIdx * TileCellSize::toRuntimeVector());
                            auto const idxInTileCell = acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), idx);
                            scatterFunctor.logEvaluator.screenDistanceSq_m = tileWindowScreening(idxInTileCell)[0];
                        }
                        collideShuffledPairs(worker, randomHandle, scatterFunctor, ptclAccess);
                    }

                    return scatterFunctor;
                });

            worker.sync();

            cellPtclLists.finalize(worker, dynamicHeap);

            if constexpr(ifDiagnostic)
            {
                auto onlyLeader = workerTeam::makeLeader(worker);
                auto accumulateDiagnostics = [&](auto& logTermSum,
                                                 auto& screenParamSum,
                                                 auto& collisionCountSum,
                                                 auto const logTerm,
                                                 auto const screenParam,
                                                 auto const collisionCount,
                                                 auto const hierarchy)
                {
                    alpaka::atomicAdd(worker.getAccelerator(), &logTermSum, logTerm, hierarchy);
                    alpaka::atomicAdd(worker.getAccelerator(), &screenParamSum, screenParam, hierarchy);
                    alpaka::atomicAdd(worker.getAccelerator(), &collisionCountSum, collisionCount, hierarchy);
                };

                ACCLIB_SMEM(worker, accumCoulombLogBlock, scalar_X);
                ACCLIB_SMEM(worker, accumScreenParamBlock, scalar_X);
                ACCLIB_SMEM(worker, collisionCountBlock, uint64_t);
                onlyLeader(
                    [&]()
                    {
                        accumCoulombLogBlock = 0.0_X;
                        accumScreenParamBlock = 0.0_X;
                        collisionCountBlock = 0.0_X;
                    });
                worker.sync();
                cellLoop(
                    [&](uint32_t const idx, auto const& scatterFunctor)
                    {
                        auto useCount = static_cast<uint64_t>(scatterFunctor.useCount);
                        if(useCount > 0u)
                            accumulateDiagnostics(
                                accumCoulombLogBlock,
                                accumScreenParamBlock,
                                collisionCountBlock,
                                static_cast<scalar_X>(scatterFunctor.accumCoulombLog),
                                static_cast<scalar_X>(scatterFunctor.accumScreenParam),
                                useCount,
                                ::alpaka::hierarchy::Threads{});
                    },
                    scatterFunctorLane);

                worker.sync();

                onlyLeader(
                    [&]()
                    {
                        accumulateDiagnostics(
                            accumCoulombLogBox[0],
                            accumScreenParamBox[0],
                            collisionCountBox[0],
                            accumCoulombLogBlock,
                            accumScreenParamBlock,
                            collisionCountBlock,
                            ::alpaka::hierarchy::Blocks{});
                    });
            }
        }

        template<typename T_Executor, typename T_CellLoop, typename T_CellLists, typename T_RandomHandle>
        DEVICE_INLINE static void shuffleCellLists(
            T_Executor const& worker,
            T_CellLoop& cellLoop,
            T_CellLists& cellPtclLists,
            T_RandomHandle& randomHandle)
        {
            cellLoop(
                [&](uint32_t const linearIdx)
                {
                    detail::shuffle(
                        worker,
                        cellPtclLists.cellIndexPtrAt(linearIdx),
                        cellPtclLists.size(linearIdx),
                        randomHandle);
                });
        }

        template<typename T_Executor, typename T_RandomHandle, typename T_ScatterFunctor, typename T_CellView>
        DEVICE_INLINE static void collideShuffledPairs(
            T_Executor const& worker,
            T_RandomHandle& randomHandle,
            T_ScatterFunctor& scatterFunctor,
            T_CellView const& ptclAccess)
        {
            uint32_t const countAll = ptclAccess.size();
            uint32_t const pairTotal = (countAll + 1u) / 2u;
            for(uint32_t pairIdx = 0u; pairIdx < pairTotal; ++pairIdx)
            {
                uint32_t const first = 2u * pairIdx;
                uint32_t const second = first + 1u < countAll ? first + 1u : 0u;
                auto ptclEven = ptclAccess[first];
                auto ptclOdd = ptclAccess[second];

                scatterFunctor.repeatFactor = repeatFactor(countAll, pairIdx);
                scatterFunctor(detail::makeScatterContext(worker, randomHandle), ptclEven, ptclOdd);
            }
        }
    };

    template<
        typename T_CollisionOp,
        typename T_PredicatePair,
        typename T_ParticleGroup,
        uint32_t colliderIndex,
        uint32_t pairIndex>
    struct DoSameSpeciesCollision;

    template<typename T_CollisionOp, typename T_Predicate, typename T_ParticleGroup, uint32_t colliderIndex, uint32_t pairIndex>
    struct DoSameSpeciesCollision<T_CollisionOp, PredicatePair<T_Predicate, T_Predicate>, T_ParticleGroup, colliderIndex, pairIndex>
    {
        void operator()(std::shared_ptr<DeviceMemoryPool> const& memPool, uint32_t currentStep, IdCounter idCounter)
        {
            using Species = T_ParticleGroup;
            using PageType = typename Species::PageType;
            using Filter = typename T_Predicate::template apply<Species>::type;
            using PairScatterFunctor = T_CollisionOp;

            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            auto species = dc.get<Species>(PageType::getName());

            auto const tiler = makeAreaTiler<INNER + OUTER>(species->cellDescriptor());

            using RandomHandleFactory = acclib::random::PrngProvider<spatialDims, random::Generator>;
            using Kernel = typename PairScatterFunctor::IntraKernelType;

            constexpr bool ifDiagnostic = PairScatterFunctor::debugEnabled_m;
            if constexpr(ifDiagnostic)
            {
                using ScalarTally = GridStore<scalar_X, AXES1>;
                using CountTally = GridStore<uint64_t, AXES1>;

                ScalarTally accumCoulombLog(NdVector<AXES1>(1));
                accumCoulombLog.getDeviceStore().setValue(0.0_X);
                ScalarTally accumScreenParam(NdVector<AXES1>(1));
                accumScreenParam.getDeviceStore().setValue(0.0_X);
                CountTally collisionCount(NdVector<AXES1>(1));
                collisionCount.getDeviceStore().setValue(0u);

                ACCLIB_LOCKSTEP_KERNEL(Kernel{}).config(tiler.launchGridExtent(), *species)(
                    species->getDevicePtclBox(),
                    tiler,
                    memPool->getAllocatorHandle(),
                    RandomHandleFactory::newRandomHandle(),
                    PairScatterFunctor(currentStep),
                    particles::filter::OneInputInterface<Filter>{currentStep, idCounter},
                    accumCoulombLog.getDeviceStore().getAccessor(),
                    accumScreenParam.getDeviceStore().getAccessor(),
                    collisionCount.getDeviceStore().getAccessor());

                accumCoulombLog.downloadToHost();
                accumScreenParam.downloadToHost();
                collisionCount.downloadToHost();

                scalar_X reducedMeanCoulombLog;
                scalar_X reducedScreenParam;
                uint64_t reducedCollisionCount;

                mpi::MPISubgroupReducer reduce{};
                reduce(
                    acclib::math::operation::Add(),
                    &reducedMeanCoulombLog,
                    accumCoulombLog.getHostStore().data(),
                    1,
                    mpi::reductionStrategies::Reduce());
                reduce(
                    acclib::math::operation::Add(),
                    &reducedScreenParam,
                    accumScreenParam.getHostStore().data(),
                    1,
                    mpi::reductionStrategies::Reduce());
                reduce(
                    acclib::math::operation::Add(),
                    &reducedCollisionCount,
                    collisionCount.getHostStore().data(),
                    1,
                    mpi::reductionStrategies::Reduce());

                if(reduce.isResultReady(mpi::reductionStrategies::Reduce()))
                {
                    std::ofstream dumpFile{};
                    std::string fileName = "debug_values_collider_" + std::to_string(colliderIndex) + "_species_pair_"
                                           + std::to_string(pairIndex) + ".dat";
                    dumpFile.open(fileName.c_str(), std::ofstream::out | std::ostream::app);
                    dumpFile << currentStep << " "
                            << reducedMeanCoulombLog / static_cast<scalar_X>(reducedCollisionCount) << " "
                            << reducedScreenParam / static_cast<scalar_X>(reducedCollisionCount) << std::endl;
                    dumpFile.flush();
                    dumpFile.close();
                }
            }
            else
            {
                ACCLIB_LOCKSTEP_KERNEL(Kernel{}).config(tiler.launchGridExtent(), *species)(
                    species->getDevicePtclBox(),
                    tiler,
                    memPool->getAllocatorHandle(),
                    RandomHandleFactory::newRandomHandle(),
                    PairScatterFunctor(currentStep),
                    particles::filter::OneInputInterface<Filter>{currentStep, idCounter},
                    nullptr,
                    nullptr,
                    nullptr);
            }
        }
    };

}
