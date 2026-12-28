
#pragma once

#include "acclib/kernel/atomic.hpp"
#include "acclib/workerTeam.hpp"
#include "acclib/mappings/kernel/AreaTiling.hpp"
#include "acclib/memory/buffers/GridStore.hpp"
#include "acclib/memory/shared/Allocate.hpp"
#include "acclib/particles/algorithm/IndexSweep.hpp"
#include "acclib/particles/memory/dataRecords/PagePointer.hpp"
#include "acclib/particles/particleSelector/PredicateFactory.hpp"
#include "acclib/particles/particleSelector/PositionPredicate.hpp"
#include "acclib/traits/WorkerCountOf.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    struct KernelTallyParticles
    {
        template<typename T_ParticleView, typename T_Predicate, typename T_Tiling, typename T_ParticlePredicate, typename T_Executor>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_ParticleView pb,
            unsigned64_cu* gTally,
            T_Predicate filter,
            T_Tiling const tiler,
            T_ParticlePredicate ptclFilter) const
        {
            constexpr uint32_t dim = T_Tiling::Dim;

            ACCLIB_SMEM(worker, counter, int);
            NdVector<dim> const linearTileIdx(tiler.getTileCellIndex(NdVector<dim>(worker.blockDomainIndexND())));

            auto onlyLeader = workerTeam::makeLeader(worker);

            auto particleLoop = acclib::particles::algorithm::acc::makeIndexSweep(worker, pb, linearTileIdx);

            onlyLeader([&]() { counter = 0; });

            worker.sync();

            if(!particleLoop.hasPtcls())
                return;
            filter.setTileCellPosition((linearTileIdx - tiler.getGuardingTileCells()) * tiler.getTileCellSize());

            auto accPtclFilter = ptclFilter(worker, linearTileIdx - tiler.getGuardingTileCells());

            particleLoop(
                [&counter, &filter, &accPtclFilter](auto const& laneExecutor, auto& particle)
                {
                    bool const passesFilter = filter(particle);
                    if(passesFilter)
                    {
                        if(accPtclFilter(laneExecutor, particle))
                            kernel::concurrentIncrement(laneExecutor, &counter, ::alpaka::hierarchy::Threads{});
                    }
                });

            worker.sync();

            onlyLeader(
                [&]()
                {
                    alpaka::atomicAdd(
                        worker.getAccelerator(),
                        gTally,
                        static_cast<unsigned64_cu>(counter),
                        ::alpaka::hierarchy::Blocks{});
                });
        }
    };

    namespace particleTally
    {
        template<uint32_t REGION, class ParticleStoreType, class Filter, class CellGeometry, typename T_ParticlePredicate>
        unsigned64_cu tallyOnDevice(
            ParticleStoreType& buffer,
            CellGeometry cellSetup,
            Filter filter,
            T_ParticlePredicate& ptclFilter)
        {
            GridStore<unsigned64_cu, AXES1> counter(NdVector<AXES1>(1));

            auto const tiler = makeAreaTiler<REGION>(cellSetup);

            ACCLIB_LOCKSTEP_KERNEL(KernelTallyParticles{})
                .config(tiler.launchGridExtent(), buffer)(
                    buffer.getDevicePtclBox(),
                    counter.getDeviceStore().data(),
                    filter,
                    tiler,
                    ptclFilter);

            counter.downloadToHost();
            return *(counter.getHostStore().getAccessor());
        }

        template<class ParticleStoreType, class Filter, class CellGeometry, typename T_ParticlePredicate>
        unsigned64_cu tallyOnDevice(
            ParticleStoreType& buffer,
            CellGeometry cellSetup,
            Filter filter,
            T_ParticlePredicate& ptclFilter)
        {
            return tallyOnDevice<INNER + OUTER + GHOST_REGION>(
                buffer,
                cellSetup,
                filter,
                ptclFilter);
        }

        template<uint32_t REGION, class ParticleStoreType, class CellGeometry, class IndexVec, typename T_ParticlePredicate>
        unsigned64_cu tallyOnDevice(
            ParticleStoreType& buffer,
            CellGeometry cellSetup,
            IndexVec const& origin,
            IndexVec const& size,
            T_ParticlePredicate& ptclFilter)
        {
            using positionFilterList = mp_list<typename GetPositionPredicate<IndexVec::Dim>::type>;
            using PositionFilterType = typename PredicateFactory<positionFilterList>::PredicateType;
            PositionFilterType filter;
            filter.setWindowBounds(origin, size);
            return tallyOnDevice<REGION>(buffer, cellSetup, filter, ptclFilter);
        }

        template<class ParticleStoreType, class Filter, class CellGeometry, class IndexVec, typename T_ParticlePredicate>
        unsigned64_cu tallyOnDevice(
            ParticleStoreType& buffer,
            CellGeometry cellSetup,
            IndexVec const& origin,
            IndexVec const& size,
            T_ParticlePredicate& ptclFilter)
        {
            return tallyOnDevice<INNER + OUTER + GHOST_REGION>(
                buffer,
                cellSetup,
                origin,
                size,
                ptclFilter);
        }
    }

}
