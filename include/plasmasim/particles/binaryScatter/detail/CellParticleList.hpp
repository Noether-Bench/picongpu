
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/binaryScatter/param.hpp"

#include <acclib/workerTeam/IndexSweep.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>
#include <acclib/random/distributions/Uniform.hpp>
#include <acclib/verify.hpp>

#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
#    include <mallocMC/mallocMC.hpp>
#endif

namespace plasmasim::particles::binaryScatter
{
    namespace detail
    {
        DEVICE_INLINE constexpr uint32_t divideRoundUp(uint32_t const value, uint32_t const divisor)
        {
            return (value + divisor - 1u) / divisor;
        }

        template<typename T_Executor>
        DEVICE_INLINE uint32_t incrementCellCounter(T_Executor const& worker, uint32_t& counter)
        {
            return alpaka::atomicAdd(worker.getAccelerator(), &counter, 1u, ::alpaka::hierarchy::Threads{});
        }

        template<typename T_ParticleStore, uint32_t T_cellCount>
        struct CellParticleList
        {
        private:
            memory::Array<uint32_t*, T_cellCount> cellIndexPtrs;

            memory::Array<uint32_t, T_cellCount> numPtcls;

            using PagePtrType = typename T_ParticleStore::PagePtr;

            PagePtrType* pagePtr = nullptr;

        public:

            struct CellParticleView
            {
                PagePtrType* m_pagePtrList = nullptr;
                uint32_t* m_ptclIdxList = nullptr;
                uint32_t m_numParts = 0u;

                static constexpr uint32_t pageCapacity = PagePtrType::type::pageCapacity;

                DEVICE_INLINE CellParticleView(uint32_t* ptclIdxList, uint32_t const numPtcls, PagePtrType* pagePtrList)
                    : m_pagePtrList(pagePtrList)
                    , m_ptclIdxList(ptclIdxList)
                    , m_numParts(numPtcls)
                {
                }

                DEVICE_INLINE uint32_t size() const
                {
                    return m_numParts;
                }

                struct PageSlot
                {
                    uint32_t page;
                    uint32_t slot;
                };

                DEVICE_INLINE static PageSlot locate(uint32_t const tileSlot)
                {
                    uint32_t const page = tileSlot / pageCapacity;
                    return PageSlot{page, tileSlot - page * pageCapacity};
                }

                DEVICE_INLINE auto operator[](uint32_t idx) const
                {
                    PageSlot const at = locate(m_ptclIdxList[idx]);
                    return m_pagePtrList[at.page][at.slot];
                }
            };

            DEVICE_INLINE uint32_t& size(uint32_t tileCellCoord)
            {
                return numPtcls[tileCellCoord];
            }

            DEVICE_INLINE uint32_t* cellIndexPtrAt(uint32_t tileCellCoord)
            {
                return cellIndexPtrs[tileCellCoord];
            }

            template<typename T_Executor, typename T_AllocHandle, typename T_ParticleCountArray>
            DEVICE_INLINE void init(
                T_Executor const& worker,
                T_AllocHandle& dynamicHeap,
                T_ParticleStore& pb,
                NdVector<spatialDims> linearTileIdx,
                T_ParticleCountArray& numPtclArray)
            {
                collectPagePointers(worker, dynamicHeap, pb, linearTileIdx);
                reserveCellIndexLists(worker, dynamicHeap, numPtclArray);
            }

            template<typename T_Executor, typename T_AllocHandle>
            DEVICE_INLINE void collectPagePointers(
                T_Executor const& worker,
                T_AllocHandle& dynamicHeap,
                T_ParticleStore& pb,
                NdVector<spatialDims> const& linearTileIdx)
            {
                constexpr uint32_t pageCapacity = T_ParticleStore::pageCapacity;
                auto onlyLeader = workerTeam::makeLeader(worker);
                onlyLeader(
                    [&]()
                    {
                        auto& tileCell = pb.getTileCell(linearTileIdx);
                        uint32_t numParticlesInTileCell = tileCell.getParticleTotal();

                        uint32_t numPagesPerTile = divideRoundUp(numParticlesInTileCell, pageCapacity);
                        constexpr uint32_t pagePtrBytes = sizeof(typename T_ParticleStore::PagePtr);

                        constexpr uint32_t pageListBlockSize = cellListBatchSize * pagePtrBytes;
                        pagePtr = (PagePtrType*)
                            reserveHeapBytes<pageListBlockSize>(worker, numPagesPerTile * pagePtrBytes, dynamicHeap);

                        uint32_t pageId = 0u;
                        for(auto frame = pb.getFirstPage(linearTileIdx); frame.isValid(); frame = pb.getNextPage(frame))
                            pagePtr[pageId++] = frame;
                    });
            }

            template<typename T_Executor, typename T_AllocHandle, typename T_ParticleCountArray>
            DEVICE_INLINE void reserveCellIndexLists(
                T_Executor const& worker,
                T_AllocHandle& dynamicHeap,
                T_ParticleCountArray& numPtclArray)
            {
                auto cellLoop = workerTeam::makeIndexSweep<T_cellCount>(worker);
                cellLoop(
                    [&](uint32_t const tileCellCoord)
                    {
                        constexpr uint32_t blockSizePerCell = cellListBatchSize * sizeof(uint32_t);
                        uint32_t const numPartsInCell = numPtclArray[tileCellCoord];
                        cellIndexPtrs[tileCellCoord] = (uint32_t*)
                            reserveHeapBytes<blockSizePerCell>(worker, sizeof(uint32_t) * numPartsInCell, dynamicHeap);
                        numPtcls[tileCellCoord] = 0u;
                    });
            }

            template<typename T_Executor, typename T_Predicate>
            DEVICE_INLINE void linkPagesToCells(
                T_Executor const& worker,
                T_ParticleStore& pb,
                NdVector<spatialDims> const& linearTileIdx,
                T_Predicate& filter)
            {
                auto pageLoop
                    = acclib::particles::algorithm::acc::makeVisitPage<acclib::particles::algorithm::acc::Forward>(
                        worker,
                        pb,
                        linearTileIdx);
                uint32_t pageSlot = 0u;

                pageLoop(
                    [&](auto const& laneExecutor, auto& pageLane)
                    {
                        auto forEachParticleInPage = pageLoop.lockstepVisit();
                        uint32_t const pageBaseIdx = pageSlot * numPageSlots;

                        forEachParticleInPage(
                            [&](uint32_t const linearIdx, auto& frame)
                            {
                                auto particle = frame[linearIdx];

                                if(particle[multiplicityTag_] != 0 && filter(worker, particle))
                                    appendToCell(worker, particle[cellInTile_], pageBaseIdx + linearIdx);
                            },
                            pageLane);
                        ++pageSlot;
                    });
            }

            template<typename T_Executor, typename T_CellIdx>
            DEVICE_INLINE void appendToCell(T_Executor const& worker, T_CellIdx const ptclLocalIndex, uint32_t const ptclInTileCellIdx)
            {
                uint32_t ptclOffset = incrementCellCounter(worker, size(ptclLocalIndex));
                cellIndexPtrAt(ptclLocalIndex)[ptclOffset] = ptclInTileCellIdx;
            }

            template<typename T_Executor, typename T_AllocHandle>
            DEVICE_INLINE void finalize(T_Executor const& worker, T_AllocHandle& dynamicHeap)
            {
                auto onlyLeader = workerTeam::makeLeader(worker);
                onlyLeader(
                    [&]()
                    {
                        if(pagePtr != nullptr)
                        {
#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
                            dynamicHeap.free(worker.getAccelerator(), (void*) pagePtr);
#else
                            delete(pagePtr);
#endif
                            pagePtr = nullptr;
                        }
                    });
                auto cellLoop = workerTeam::makeIndexSweep<T_cellCount>(worker);
                cellLoop(
                    [&](uint32_t const tileCellCoord)
                    {
                        if(cellIndexPtrs[tileCellCoord] != nullptr)
                        {
#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
                            dynamicHeap.free(worker.getAccelerator(), (void*) cellIndexPtrs[tileCellCoord]);
#else
                            delete(cellIndexPtrs[tileCellCoord]);
#endif
                            cellIndexPtrs[tileCellCoord] = nullptr;
                        }
                    });
            }

            DEVICE_INLINE auto getCellView(uint32_t tileCellCoord)
            {
                return CellParticleView(cellIndexPtrAt(tileCellCoord), size(tileCellCoord), pagePtr);
            }

        private:
            template<uint32_t T_blockBytes, typename T_AllocHandle, typename T_Executor>
            DEVICE_INLINE void* reserveHeapBytes(T_Executor const& worker, uint32_t const bytes, T_AllocHandle& dynamicHeap)
            {
                void* ptr = nullptr;
                uint32_t const numChunks = divideRoundUp(bytes, T_blockBytes);
                uint32_t const paddedBytes = numChunks * T_blockBytes;
                if(bytes != 0u)
                {
                    int const maxRetries = 13;
                    for(int attemptIdx = 0; attemptIdx < maxRetries; ++attemptIdx)
                    {
#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
                        ptr = dynamicHeap.malloc(worker.getAccelerator(), paddedBytes);
#else
                        return (void**) new uint8_t[paddedBytes];
#endif

                        if(ptr != nullptr)
                        {
                            break;
                        }
                    }
                    ACCLIB_DEVICE_VERIFY_MSG(
                        ptr != nullptr,
                        "Error: Out of device heap memory in %s:%u\n",
                        __FILE__,
                        __LINE__);
                }
                return ptr;
            }
        };

        template<
            typename T_Executor,
            typename T_CellLoop,
            typename T_ParticleStore,
            typename T_ValueArray,
            typename T_Predicate>
        DEVICE_INLINE void histogramPerCell(
            T_Executor const& worker,
            T_CellLoop& cellLoop,
            T_ParticleStore& pb,
            NdVector<spatialDims> const& linearTileIdx,
            T_Predicate& filter,
            T_ValueArray& perCellCount)
        {
            cellLoop([&](uint32_t const linearIdx) { perCellCount[linearIdx] = 0u; });
            worker.sync();
            auto particleLoop = acclib::particles::algorithm::acc::makeIndexSweep(worker, pb, linearTileIdx);
            particleLoop(
                [&](auto const& laneExecutor, auto& particle)
                {
                    if(filter(worker, particle))
                    {
                        auto ptclLocalIndex = particle[cellInTile_];
                        incrementCellCounter(worker, perCellCount[ptclLocalIndex]);
                    }
                });
        }

        template<typename T_Executor, typename T_RandomHandle>
        DEVICE_INLINE void shuffle(T_Executor const& worker, uint32_t* ptr, uint32_t numElements, T_RandomHandle& randomHandle)
        {
            using UniformIndexDistribution = acclib::random::distributions::Uniform<uint32_t>;
            auto rng = randomHandle.template bindSampler<UniformIndexDistribution>();
            if(numElements < 2u)
                return;
            for(uint32_t last = numElements - 1u; last != 0u; --last)
            {
                uint32_t const p = rng(worker) % (last + 1u);
                if(p != last)
                {
                    uint32_t const drawnEntry = ptr[p];
                    ptr[p] = ptr[last];
                    ptr[last] = drawnEntry;
                }
            }
        }

        template<
            typename T_Executor,
            typename T_CellLoop,
            typename T_AllocHandle,
            typename T_ValueArray,
            typename T_Predicate,
            typename T_ParticleStore,
            uint32_t T_numCellParticleListCells>
        DEVICE_INLINE void buildCellLists(
            T_Executor const& worker,
            T_CellLoop cellLoop,
            T_ParticleStore& pb,
            NdVector<spatialDims> linearTileIdx,
            T_Predicate filter,
            T_AllocHandle dynamicHeap,
            T_ValueArray& perCellCount,
            CellParticleList<T_ParticleStore, T_numCellParticleListCells>& cellListStore)
        {
            histogramPerCell(worker, cellLoop, pb, linearTileIdx, filter, perCellCount);
            worker.sync();
            cellListStore.init(worker, dynamicHeap, pb, linearTileIdx, perCellCount);
            worker.sync();
            cellListStore.linkPagesToCells(worker, pb, linearTileIdx, filter);
            worker.sync();
        }
    }
}
