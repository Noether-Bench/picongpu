
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/eventHub/events/kernelEventHooks.hpp>
#include <acclib/workerTeam/IndexSweep.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/mappings/kernel/RangeTiling.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>
#include <acclib/particles/operations/CopyFilteredPages.hpp>
#include <acclib/particles/particleSelector/PredicateFactory.hpp>
#include <acclib/particles/particleSelector/PositionPredicate.hpp>

#include <boost/mpl/placeholders.hpp>

#include <algorithm>
#include <type_traits>

namespace plasmasim
{
    namespace openPMD
    {
        struct KernelTileCellHistogram
        {
            template<
                typename T_Tiling,
                typename T_Executor,
                typename T_PtclBox,
                typename T_Predicate,
                typename T_LocationFilter>
            DEVICE_INLINE void operator()(
                T_Executor const& worker,
                T_PtclBox pb,
                uint32_t* particlesPerTileCell,
                T_Predicate filter,
                T_LocationFilter locationFilter,
                T_Tiling tiler) const
            {
                NdVector<spatialDims> const tileCellIdxND(tiler.getTileCellIndex(worker.blockDomainIndexND()));

                ACCLIB_SMEM(worker, blockParticleCount, uint32_t);

                auto onlyLeader = workerTeam::makeLeader(worker);
                onlyLeader([&]() { blockParticleCount = 0u; });

                worker.sync();

                auto particleLoop = acclib::particles::algorithm::acc::makeIndexSweep(worker, pb, tileCellIdxND);
                if(particleLoop.hasPtcls())
                {
                    uint32_t ptclCount = 0u;
                    auto accSelector = filter(worker, tileCellIdxND - tiler.getGuardingTileCells());
                    locationFilter.setTileCellPosition(
                        (tileCellIdxND - tiler.getGuardingTileCells()) * tiler.getTileCellSize());
                    particleLoop(
                        [&accSelector, &locationFilter, &worker, &ptclCount](auto const& laneExecutor, auto& particle)
                        {
                            if(accSelector(laneExecutor, particle) && locationFilter(particle))
                            {
                                ptclCount++;
                            }
                        });

                    worker.sync();
                    alpaka::atomicAdd(worker.getAccelerator(), &blockParticleCount, ptclCount, alpaka::hierarchy::Threads{});
                }

                worker.sync();

                auto linearTileIdx = tiler.linearTileIdx(worker.blockDomainIndexND());
                onlyLeader([&]() { particlesPerTileCell[linearTileIdx] = blockParticleCount; });
            }
        };

        struct DumpChunkSpec
        {
            size_t beginTileCellIdx = 0u;
            size_t endTileCellIdx = 0u;
            size_t chunkParticleTotal = 0u;
        };

        struct ParticleIoChunkPlan
        {
            std::vector<DumpChunkSpec> ranges;
            size_t maxChunkParticles = 0u;
            size_t summedParticleCount = 0u;

            void emplace(size_t beginTileCellIdx, size_t endTileCellIdx, size_t chunkParticleTotal)
            {
                ranges.push_back({beginTileCellIdx, endTileCellIdx, chunkParticleTotal});
                maxChunkParticles = std::max(maxChunkParticles, chunkParticleTotal);
            }
        };

        template<typename T_IoSettings, typename T_SpeciesHandle, typename T_ParticlePredicate>
        inline ParticleIoChunkPlan createTileCellRangeChunks(
            T_IoSettings* params,
            T_SpeciesHandle& speciesHolder,
            T_ParticlePredicate particleSelector,
            size_t particleByteSize)
        {
            auto const areaTiler = makeAreaTiler<INNER + OUTER>(*(params->cellSetup));
            auto rangeTiler = makeRangeTiler(areaTiler);

            auto tileCellHistogram = alpaka::allocMappedBufIfSupported<uint32_t, BufferIndexType>(
                manager::Device<CpuDevice>::get().current(),
                manager::Device<AcceleratorDevice>::get().getPlatformHandle(),
                MemSpace<AXES1>(rangeTiler.size()).toMemoryIndexVec());
            uint32_t* perTileCountHistogram = alpaka::getPtrNative(tileCellHistogram);

            using ActivePositionFilterList = mp_list<typename GetPositionPredicate<spatialDims>::type>;
            using PositionFilterType = typename PredicateFactory<ActivePositionFilterList>::PredicateType;
            PositionFilterType locationFilter;
            locationFilter.setWindowBounds(params->windowOriginInDomain, params->window.localDimensions.size);

            ACCLIB_LOCKSTEP_KERNEL(KernelTileCellHistogram{})
                .config(rangeTiler.launchGridExtent(), *speciesHolder)(
                    speciesHolder->getDevicePtclBox(),
                    perTileCountHistogram,
                    particleSelector,
                    locationFilter,
                    rangeTiler);
            eventHub::currentTransactionEvent().awaitTaskDone();

            size_t chunkBufferBytes = params->particleBufferMiB * 1024u * 1024u;

            log<codeLog::FILE_IO>("openPMD: Max particle chunk buffer size set by user: %1% MiB")
                % params->particleBufferMiB;

            size_t chunkParticleLimit = chunkBufferBytes / particleByteSize;
            size_t currentChunkSize = 0u;

            ParticleIoChunkPlan ioChunkPlan;

            size_t lastBeginTileCellIdx = 0u;
            for(size_t tilecellIdx = 0u; tilecellIdx <= rangeTiler.size(); ++tilecellIdx)
            {
                if(tilecellIdx < rangeTiler.size())
                {
                    if(perTileCountHistogram[tilecellIdx] > chunkParticleLimit)
                    {
                        size_t minimumChunkCapacity = perTileCountHistogram[tilecellIdx];
                        std::cerr << "Warning: more particles per tilecell than we can fit into "
                                  << (chunkParticleLimit * particleByteSize)
                                  << "byte, chunk limit is increased to "
                                  << (minimumChunkCapacity * particleByteSize) << " bytes." << std::endl;
                        chunkParticleLimit = minimumChunkCapacity;
                    }
                    size_t candidateChunkBytes = currentChunkSize + perTileCountHistogram[tilecellIdx];
                    if(candidateChunkBytes > chunkParticleLimit)
                    {
                        ioChunkPlan.emplace(lastBeginTileCellIdx, tilecellIdx, currentChunkSize);
                        currentChunkSize = perTileCountHistogram[tilecellIdx];
                        lastBeginTileCellIdx = tilecellIdx;
                    }
                    else
                    {
                        currentChunkSize += perTileCountHistogram[tilecellIdx];
                    }
                    ioChunkPlan.summedParticleCount += perTileCountHistogram[tilecellIdx];
                }
                else if(currentChunkSize != 0u)
                {
                    ioChunkPlan.emplace(lastBeginTileCellIdx, tilecellIdx, currentChunkSize);
                }
            }

            return ioChunkPlan;
        }
    }
}
