
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/FieldScratch.hpp"
#include "plasmasim/particles/binaryScatter/detail/ScatterContext.hpp"
#include "plasmasim/particles/binaryScatter/detail/CellParticleList.hpp"
#include "plasmasim/particles/binaryScatter/detail/estimateCellDensity.hpp"
#include "plasmasim/particles/binaryScatter/collisionFieldIds.hpp"
#include "plasmasim/particles/filter/OneInputInterface_iface.hpp"

#include <acclib/workerTeam.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/Reduce.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>
#include <acclib/random/PrngProvider.hpp>
#include <acclib/random/distributions/Uniform.hpp>

#include <array>
#include <cstddef>
#include <cstdio>

namespace plasmasim::particles::binaryScatter
{
    template<bool useScreenDistance>
    struct CrossSpeciesCollision
    {
        HOST_INLINE CrossSpeciesCollision()
        {
            constexpr auto numScreeningPopulations
                = acclib::mp_size<plasmasim::particles::binaryScatter::ScreeningSpeciesSeq>::value;
            ACCLIB_CASSERT_MSG(
                _screen_population_must_not_be_empty_for_dynamic_log,
                (useScreenDistance && numScreeningPopulations > 0u) || !useScreenDistance);
            if constexpr(useScreenDistance)
            {
                constexpr uint32_t slot = screeningSlotId;
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto field = dc.get<FieldScratch>(FieldScratch::getSimDataId(slot));
                shieldRadiusSq = (field->getGridStorage().getDeviceStore().getAccessor());
            }
        }

    private:
        ACCLIB_ALIGN(shieldRadiusSq, FieldScratch::FieldViewType);

        template<
            typename T_Executor,
            typename T_LogTerm,
            typename T_ScreenParam,
            typename T_CollisionCount,
            typename T_ExecLevel>
        DEVICE_INLINE static void addDiagnosticSums(
            T_Executor const& worker,
            T_LogTerm const logTerm,
            T_ScreenParam const screenParam,
            T_CollisionCount const collisionCount,
            T_ExecLevel const hierarchy,
            T_LogTerm* logTermSum,
            T_ScreenParam* screenParamSum,
            T_CollisionCount* collisionCountSum)
        {
            alpaka::atomicAdd(worker.getAccelerator(), logTermSum, logTerm, hierarchy);
            alpaka::atomicAdd(worker.getAccelerator(), screenParamSum, screenParam, hierarchy);
            alpaka::atomicAdd(worker.getAccelerator(), collisionCountSum, collisionCount, hierarchy);
        }

        DEVICE_INLINE auto cellScreenDistanceSq(NdVector<spatialDims> const& linearTileIdx, int32_t const flatCellIdx) const
        {
            auto const tileWindowScreening = shieldRadiusSq.shift(linearTileIdx * TileCellSize::toRuntimeVector());
            auto const idxInTileCell = acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), flatCellIdx);
            return tileWindowScreening(idxInTileCell)[0];
        }

        struct PairingCounts
        {
            uint32_t shorter;
            uint32_t longer;
        };

        DEVICE_INLINE static uint32_t repeatFactor(PairingCounts const& counts, uint32_t const idx)
        {
            if(counts.longer <= counts.shorter)
                return 1u;

            uint32_t repeat_factor = counts.longer / counts.shorter;
            uint32_t modulo = counts.longer % counts.shorter;
            if((idx % counts.shorter) < modulo)
                repeat_factor += 1u;
            return repeat_factor;
        }

    public:
        template<
            typename T_PtclBox0,
            typename T_PtclBox1,
            typename T_Tiling,
            typename T_Executor,
            typename T_AllocHandle,
            typename T_RandomHandle,
            typename T_SrcScatterFunctor,
            typename T_Predicate0,
            typename T_Selector1,
            typename T_AccumCoulombLogBox,
            typename T_AccumScreenParamBox,
            typename T_CollisionCountBox>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_PtclBox0 pb0,
            T_PtclBox1 pb1,
            T_Tiling const tiler,
            T_AllocHandle dynamicHeap,
            T_RandomHandle randomHandle,
            T_SrcScatterFunctor const srcScatterFunctor,
            T_Predicate0 selector0,
            T_Selector1 selector1,
            T_AccumCoulombLogBox accumCoulombLogBox,
            T_AccumScreenParamBox accumScreenParamBox,
            T_CollisionCountBox collisionCountBox) const
        {
            using namespace acclib::particles::operations;

            constexpr uint32_t numCellsPerTile = acclib::math::CT::extentProd<TileCellSize>::type::value;

            using Page0 = typename T_PtclBox0::PageType;
            using Page1 = typename T_PtclBox1::PageType;

            ACCLIB_SMEM(worker, perCellCount, memory::Array<uint32_t, numCellsPerTile>);

            ACCLIB_SMEM(worker, ptclCellList0, detail::CellParticleList<T_PtclBox0, numCellsPerTile>);
            ACCLIB_SMEM(worker, ptclCellList1, detail::CellParticleList<T_PtclBox1, numCellsPerTile>);
            ACCLIB_SMEM(worker, densityBuf0, memory::Array<scalar_X, numCellsPerTile>);
            ACCLIB_SMEM(worker, densityBuf1, memory::Array<scalar_X, numCellsPerTile>);

            constexpr bool ifMeanLog = !std::is_same<T_AccumCoulombLogBox, std::nullptr_t>::value;
            constexpr bool ifMeanScreenParam = !std::is_same<T_AccumScreenParamBox, std::nullptr_t>::value;
            constexpr bool ifCountCollisions = !std::is_same<T_CollisionCountBox, std::nullptr_t>::value;
            constexpr bool ifDiagnostic = ifMeanLog && ifMeanScreenParam && ifCountCollisions;

            NdVector<spatialDims> const linearTileIdx = tiler.getTileCellIndex(worker.blockDomainIndexND());

            auto& tileCell0 = pb0.getTileCell(linearTileIdx);
            uint32_t ptclTotal0 = tileCell0.getParticleTotal();

            auto& tileCell1 = pb1.getTileCell(linearTileIdx);
            uint32_t ptclTotal1 = tileCell1.getParticleTotal();

            if(ptclTotal0 == 0 || ptclTotal1 == 0)
                return;

            NdVector<spatialDims> const localTileOffset = linearTileIdx - tiler.getGuardingTileCells();
            seedTileRandom(worker, randomHandle, localTileOffset);

            auto accSelector0 = selector0(worker, localTileOffset);
            auto accSelector1 = selector1(worker, localTileOffset);

            auto cellLoop = workerTeam::makeIndexSweep<numCellsPerTile>(worker);

            buildCellLists(worker, cellLoop, pb0, linearTileIdx, accSelector0, dynamicHeap, perCellCount, ptclCellList0);

            buildCellLists(worker, cellLoop, pb1, linearTileIdx, accSelector1, dynamicHeap, perCellCount, ptclCellList1);

            using PagePtr0 = typename T_PtclBox0::PagePtr;
            using PagePtr1 = typename T_PtclBox1::PagePtr;
            detail::estimateCellDensity<PagePtr0>(worker, cellLoop, ptclCellList0, accSelector0, densityBuf0);
            detail::estimateCellDensity<PagePtr1>(worker, cellLoop, ptclCellList1, accSelector1, densityBuf1);
            worker.sync();

            shuffleLongerLists(worker, cellLoop, ptclCellList0, ptclCellList1, randomHandle);

            auto scatterFunctorLane = cellLoop(
                [&](uint32_t const linearIdx)
                {
                    return inCellScatters(
                        worker,
                        randomHandle,
                        srcScatterFunctor,
                        localTileOffset,
                        linearTileIdx,
                        densityBuf0[linearIdx],
                        densityBuf1[linearIdx],
                        ptclCellList0.getCellView(linearIdx),
                        ptclCellList1.getCellView(linearIdx),
                        linearIdx);
                });

            worker.sync();

            ptclCellList0.finalize(worker, dynamicHeap);
            ptclCellList1.finalize(worker, dynamicHeap);

            if constexpr(ifDiagnostic)
            {
                reduceDiagnostics(
                    worker,
                    cellLoop,
                    scatterFunctorLane,
                    accumCoulombLogBox,
                    accumScreenParamBox,
                    collisionCountBox);
            }
        }

        template<typename T_Executor, typename T_RandomHandle>
        DEVICE_INLINE static void seedTileRandom(
            T_Executor const& worker,
            T_RandomHandle& randomHandle,
            NdVector<spatialDims> const& localTileOffset)
        {
            auto randomOffset = NdVector<spatialDims>::create(0);
            randomOffset.x() = worker.workerOrdinal();
            auto numRandomStatesPerTile = NdVector<spatialDims>::create(1);
            numRandomStatesPerTile.x() = numPageSlots;
            randomHandle.init(localTileOffset * numRandomStatesPerTile + randomOffset);
        }

        template<
            typename T_Executor,
            typename T_CellLoop,
            typename T_CellList0,
            typename T_CellList1,
            typename T_RandomHandle>
        DEVICE_INLINE static void shuffleLongerLists(
            T_Executor const& worker,
            T_CellLoop& cellLoop,
            T_CellList0& ptclCellList0,
            T_CellList1& ptclCellList1,
            T_RandomHandle& randomHandle)
        {
            cellLoop(
                [&](uint32_t const linearIdx)
                {
                    uint32_t const firstListSize = ptclCellList0.size(linearIdx);
                    uint32_t countMax = math::max(firstListSize, ptclCellList1.size(linearIdx));

                    uint32_t* ptclIdListLong = firstListSize == countMax ? ptclCellList0.cellIndexPtrAt(linearIdx)
                                                                 : ptclCellList1.cellIndexPtrAt(linearIdx);
                    detail::shuffle(worker, ptclIdListLong, countMax, randomHandle);
                });
        }

        template<
            typename T_Executor,
            typename T_CellLoop,
            typename T_ScatterFunctorLane,
            typename T_AccumCoulombLogBox,
            typename T_AccumScreenParamBox,
            typename T_CollisionCountBox>
        DEVICE_INLINE static void reduceDiagnostics(
            T_Executor const& worker,
            T_CellLoop& cellLoop,
            T_ScatterFunctorLane& scatterFunctorLane,
            T_AccumCoulombLogBox& accumCoulombLogBox,
            T_AccumScreenParamBox& accumScreenParamBox,
            T_CollisionCountBox& collisionCountBox)
        {
            auto onlyLeader = workerTeam::makeLeader(worker);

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
                [&](uint32_t idx, auto const& scatterFunctor)
                {
                    auto const useCount = static_cast<uint64_t>(scatterFunctor.useCount);
                    if(useCount > 0u)
                        addDiagnosticSums(
                            worker,
                            static_cast<scalar_X>(scatterFunctor.accumCoulombLog),
                            static_cast<scalar_X>(scatterFunctor.accumScreenParam),
                            useCount,
                            ::alpaka::hierarchy::Threads{},
                            &accumCoulombLogBlock,
                            &accumScreenParamBlock,
                            &collisionCountBlock);
                },
                scatterFunctorLane);

            worker.sync();

            onlyLeader(
                [&]()
                {
                    addDiagnosticSums(
                        worker,
                        accumCoulombLogBlock,
                        accumScreenParamBlock,
                        collisionCountBlock,
                        ::alpaka::hierarchy::Blocks{},
                        &(accumCoulombLogBox[0]),
                        &(accumScreenParamBox[0]),
                        &(collisionCountBox[0]));
                });
        }

        template<
            typename T_Executor,
            typename T_RandomHandle,
            typename T_SrcScatterFunctor,
            typename T_PtclAccessor0,
            typename T_PtclAccessor1>
        DEVICE_INLINE decltype(auto) inCellScatters(
            T_Executor const& worker,
            T_RandomHandle& randomHandle,
            T_SrcScatterFunctor const& srcScatterFunctor,
            NdVector<spatialDims> const& localTileOffset,
            NdVector<spatialDims> const& linearTileIdx,
            scalar_X const& localDensity0,
            scalar_X const& localDensity1,
            T_PtclAccessor0 const& ptclAccessor0,
            T_PtclAccessor1 const& ptclAccessor1,
            [[maybe_unused]] int32_t flatCellIdx) const
        {
            uint32_t const count0 = ptclAccessor0.size();
            uint32_t const secondListSize = ptclAccessor1.size();
            uint32_t const countMin = math::min(count0, secondListSize);
            uint32_t const countMax = math::max(count0, secondListSize);

            auto destScatterFunctor
                = srcScatterFunctor(worker, localTileOffset, localDensity0, localDensity1, countMax);

            if constexpr(useScreenDistance)
                destScatterFunctor.logEvaluator.screenDistanceSq_m = cellScreenDistanceSq(linearTileIdx, flatCellIdx);

            if(countMin != 0u)
            {
                PairingCounts const counts{countMin, countMax};
                uint32_t slot0 = 0u;
                uint32_t slot1 = 0u;
                for(uint32_t i = 0; i < countMax; ++i)
                {
                    auto ptcl0 = ptclAccessor0[slot0];
                    auto ptcl1 = ptclAccessor1[slot1];
                    destScatterFunctor.repeatFactor = repeatFactor(counts, i);
                    destScatterFunctor(detail::makeScatterContext(worker, randomHandle), ptcl0, ptcl1);
                    if(++slot0 == count0)
                        slot0 = 0u;
                    if(++slot1 == secondListSize)
                        slot1 = 0u;
                }
            }
            return destScatterFunctor;
        }
    };

    template<
        typename T_CollisionOp,
        typename T_PredicatePair,
        typename T_ParticleFirst,
        typename T_Population1,
        uint32_t colliderIndex,
        uint32_t pairIndex>
    struct DoCrossSpeciesCollision
    {
        HOST_INLINE void operator()(std::shared_ptr<DeviceMemoryPool> const& memPool, uint32_t currentStep, IdCounter idCounter)
        {
            using Population0 = T_ParticleFirst;
            using PageType0 = typename Population0::PageType;
            using Selector0 = typename T_PredicatePair::first ::template apply<Population0>::type;

            using Population1 = T_Population1;
            using PageType1 = typename Population1::PageType;
            using Selector1 = typename T_PredicatePair::second ::template apply<Population1>::type;

            using PairScatterFunctor = T_CollisionOp;

            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            auto population0 = dc.get<Population0>(PageType0::getName());
            auto population1 = dc.get<Population1>(PageType1::getName());

            auto const tiler = makeAreaTiler<INNER + OUTER>(population0->cellDescriptor());

            using RandomHandleFactory = acclib::random::PrngProvider<spatialDims, random::Generator>;
            using Kernel = typename PairScatterFunctor::InterKernelType;
            constexpr bool ifDiagnostic = PairScatterFunctor::debugEnabled_m;
            if constexpr(ifDiagnostic)
            {
                GridStore<scalar_X, AXES1> accumCoulombLog(NdVector<AXES1>(1));
                accumCoulombLog.getDeviceStore().setValue(0.0_X);
                GridStore<scalar_X, AXES1> accumScreenParam(NdVector<AXES1>(1));
                accumScreenParam.getDeviceStore().setValue(0.0_X);
                GridStore<uint64_t, AXES1> collisionCount(NdVector<AXES1>(1));
                collisionCount.getDeviceStore().setValue(0u);
                ACCLIB_LOCKSTEP_KERNEL(Kernel{}).config(tiler.launchGridExtent(), *population0)(
                    population0->getDevicePtclBox(),
                    population1->getDevicePtclBox(),
                    tiler,
                    memPool->getAllocatorHandle(),
                    RandomHandleFactory::newRandomHandle(),
                    PairScatterFunctor(currentStep),
                    particles::filter::OneInputInterface<Selector0>{currentStep, idCounter},
                    particles::filter::OneInputInterface<Selector1>{currentStep, idCounter},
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
                ACCLIB_LOCKSTEP_KERNEL(Kernel{}).config(tiler.launchGridExtent(), *population0)(
                    population0->getDevicePtclBox(),
                    population1->getDevicePtclBox(),
                    tiler,
                    memPool->getAllocatorHandle(),
                    RandomHandleFactory::newRandomHandle(),
                    PairScatterFunctor(currentStep),
                    particles::filter::OneInputInterface<Selector0>{currentStep, idCounter},
                    particles::filter::OneInputInterface<Selector1>{currentStep, idCounter},
                    nullptr,
                    nullptr,
                    nullptr);
            }
        }
    };
}
