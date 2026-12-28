
#include "acclib/dimensions/NdVectorOperations.hpp"
#include "acclib/kernel/atomic.hpp"
#include "acclib/workerTeam.hpp"
#include "acclib/mappings/kernel/ExchangeTiling.hpp"
#include "acclib/memory/Array.hpp"
#include "acclib/memory/shared/Allocate.hpp"
#include "acclib/particles/algorithm/IndexSweep.hpp"
#include "acclib/particles/views/ExchangePopView.hpp"
#include "acclib/particles/views/ExchangePushView.hpp"
#include "acclib/particles/views/StoreView.hpp"
#include "acclib/particles/views/AppendView.hpp"
#include "acclib/particles/views/SliceView.hpp"
#include "acclib/particles/operations/Assign.hpp"
#include "acclib/particles/operations/DropAttributes.hpp"
#include "acclib/traits/ExchangeCount.hpp"
#include "acclib/types.hpp"

#include <cstdint>

namespace acclib
{
    template<typename T_PtclBoxView, typename T_TileCellIdxType, typename T_Executor>
    DEVICE_INLINE typename T_PtclBoxView::PagePtr getPreviousPageAndDropLastPage(
        T_Executor const& worker,
        T_PtclBoxView& pb,
        typename T_PtclBoxView::PagePtr const& frame,
        T_TileCellIdxType const& linearTileIdx)
    {
        typename T_PtclBoxView::PagePtr result = pb.getPreviousPage(frame);
        pb.removeLastPage(worker, linearTileIdx);
        return result;
    }

    template<typename T_HolePtcl, typename T_SrcPtcl>
    DEVICE_INLINE void moveParticleIntoHole(T_HolePtcl holePtcl, T_SrcPtcl srcPtcl)
    {
        using namespace particles::operations;

        holePtcl[multiplicityTag_] = 1;
        auto holeAttributes = withoutAttributes<multiplicityTag>(holePtcl);
        holeAttributes = srcPtcl;
        srcPtcl[multiplicityTag_] = 0;
    }

    struct KernelCompactHolesLastPage
    {
        template<typename T_PtclBox, typename T_Tiling, typename T_Executor>
        DEVICE_INLINE void operator()(T_Executor const& worker, T_PtclBox pb, T_Tiling tiler) const
        {
            constexpr uint32_t pageCapacity = T_PtclBox::pageCapacity;
            constexpr uint32_t dim = T_Tiling::Dim;

            using PagePtr = typename T_PtclBox::PagePtr;

            NdVector<dim> const linearTileIdx = tiler.getTileCellIndex(NdVector<dim>(worker.blockDomainIndexND()));

            ACCLIB_SMEM(worker, lastPage, PagePtr);
            ACCLIB_SMEM(worker, holeIndices_shm, memory::Array<int, pageCapacity>);
            ACCLIB_SMEM(worker, numHoles, int);
            ACCLIB_SMEM(worker, numPtcls, uint32_t);
            ACCLIB_SMEM(worker, srcHole, int);

            workerTeam::makeLeader(worker)(
                [&]()
                {
                    lastPage = pb.getLastPage(linearTileIdx);
                    numHoles = 0;
                    numPtcls = 0u;
                    srcHole = 0;
                });

            worker.sync();

            if(lastPage.isValid())
            {
                auto particleLoop = workerTeam::makeIndexSweep<pageCapacity>(worker);

                auto isOccupiedLane = particleLoop(
                    [&](uint32_t const linearIdx) -> bool
                    {
                        bool const isOccupiedSlot = lastPage[linearIdx][multiplicityTag_];
                        if(isOccupiedSlot)
                            kernel::concurrentIncrement(worker, &numPtcls, ::alpaka::hierarchy::Threads{});
                        return isOccupiedSlot;
                    });

                worker.sync();

                particleLoop(
                    [&](uint32_t const idx, bool const isOccupiedSlot)
                    {
                        if(idx < numPtcls && isOccupiedSlot == false)
                        {
                            int const localHoleIdx
                                = kernel::concurrentIncrement(worker, &numHoles, ::alpaka::hierarchy::Threads{});
                            holeIndices_shm[localHoleIdx] = idx;
                        }
                    },
                    isOccupiedLane);

                worker.sync();

                particleLoop(
                    [&](uint32_t const idx, bool const isOccupiedSlot)
                    {
                        if(idx >= numPtcls && isOccupiedSlot)
                        {
                            int const srcHoleIdx
                                = kernel::concurrentIncrement(worker, &srcHole, ::alpaka::hierarchy::Threads{});
                            int const holeIdx = holeIndices_shm[srcHoleIdx];
                            moveParticleIntoHole(lastPage[holeIdx], lastPage[idx]);
                        }
                    },
                    isOccupiedLane);
            }
            workerTeam::makeLeader(worker)(
                [&]()
                {
                    if(numPtcls != 0)
                    {
                        auto& tileCell = pb.getTileCell(linearTileIdx);
                        tileCell.setParticleTotal(tileCell.getParticleTotal() + numPtcls);
                    }
                    else
                    {
                        pb.removeLastPage(worker, linearTileIdx);
                    }
                });
        }
    };

    struct KernelCompactHoles
    {
        template<typename T_PtclBox, typename T_Tiling, typename T_Executor>
        DEVICE_INLINE void operator()(T_Executor const& worker, T_PtclBox pb, T_Tiling const tiler) const
        {
            using PagePtr = typename T_PtclBox::PagePtr;

            constexpr uint32_t pageCapacity = T_PtclBox::pageCapacity;
            constexpr uint32_t dim = T_Tiling::Dim;

            NdVector<dim> const linearTileIdx(tiler.getTileCellIndex(NdVector<dim>(worker.blockDomainIndexND())));

            ACCLIB_SMEM(worker, firstPage, PagePtr);
            ACCLIB_SMEM(worker, lastPage, PagePtr);

            ACCLIB_SMEM(worker, ptclIndices_shm, memory::Array<int, pageCapacity>);
            ACCLIB_SMEM(worker, numHoles, int);
            ACCLIB_SMEM(worker, numPtcls, int);

            uint32_t numPtclsPerTileCell = 0u;

            auto onlyLeader = workerTeam::makeLeader(worker);
            auto particleLoop = workerTeam::makeIndexSweep<pageCapacity>(worker);

            auto const keepFirstPage = [&]()
            {
                numPtclsPerTileCell += pageCapacity;
                firstPage = pb.getNextPage(firstPage);
            };

            onlyLeader(
                [&]()
                {
                    firstPage = pb.getFirstPage(linearTileIdx);
                    lastPage = pb.getLastPage(linearTileIdx);
                });

            worker.sync();

            while(firstPage.isValid() && firstPage != lastPage)
            {
                onlyLeader(
                    [&]()
                    {
                        numHoles = 0;
                        numPtcls = 0;
                    });

                worker.sync();

                auto localHoleIdxLane = particleLoop(
                    [&](uint32_t const idx)
                    {
                        int holeIdx = INVALID_LOCAL_INDEX;
                        if(firstPage[idx][multiplicityTag_] == 0)
                        {
                            holeIdx = kernel::concurrentIncrement(worker, &numHoles, ::alpaka::hierarchy::Threads{});
                        }
                        return holeIdx;
                    });

                worker.sync();

                if(numHoles != 0)
                {
                    particleLoop(
                        [&](uint32_t const linearIdx)
                        {
                            if(lastPage[linearIdx][multiplicityTag_] == 1)
                            {
                                int const localPtclIdx
                                    = kernel::concurrentIncrement(worker, &numPtcls, ::alpaka::hierarchy::Threads{});
                                ptclIndices_shm[localPtclIdx] = linearIdx;
                            }
                        });

                    worker.sync();

                    particleLoop(
                        [&](uint32_t const idx, int const localHoleIdx)
                        {
                            if(localHoleIdx < numPtcls)
                            {
                                int const ptclListIdx = ptclIndices_shm[localHoleIdx];
                                moveParticleIntoHole(firstPage[idx], lastPage[ptclListIdx]);
                            }
                        },
                        localHoleIdxLane);

                    worker.sync();

                    onlyLeader(
                        [&]()
                        {
                            if(numHoles < numPtcls)
                                keepFirstPage();
                            else
                            {
                                lastPage = getPreviousPageAndDropLastPage(worker, pb, lastPage, linearTileIdx);
                                if(numHoles == numPtcls && lastPage.isValid() && lastPage != firstPage)
                                    keepFirstPage();
                            }
                        });
                }
                else
                    onlyLeader(keepFirstPage);

                worker.sync();
            }

            onlyLeader(
                [&]()
                {
                    auto& tileCell = pb.getTileCell(linearTileIdx);
                    tileCell.setParticleTotal(numPtclsPerTileCell);
                });

            KernelCompactHolesLastPage{}(worker, pb, tiler);
        }
    };

    enum class TileCellSweep : uint8_t
    {
        Flagged,
        All
    };

    struct KernelShiftPtcls
    {
        template<typename T_PtclBox, typename Mapping, typename T_Executor, typename T_Idx>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_PtclBox pb,
            Mapping tiler,
            T_Idx numTileCellsWithGuard,
            TileCellSweep const sweep) const
        {
            using PtclBox = T_PtclBox;
            using PageType = typename PtclBox::PageType;
            using PagePtr = typename PtclBox::PagePtr;

            ACCLIB_CONSTEXPR_CAPTURE uint32_t dim = Mapping::Dim;
            constexpr uint32_t pageCapacity = T_PtclBox::pageCapacity;
            constexpr uint32_t exchangeCount = traits::ExchangeCount<dim>::value;

            ACCLIB_SMEM(worker, destPages, memory::Array<PagePtr, exchangeCount * 2>);
            ACCLIB_SMEM(worker, destPagesCounter, memory::Array<uint32_t, exchangeCount>);

            ACCLIB_SMEM(worker, isProcessedTileCell, bool);

            NdVector<dim> const linearTileIdx = tiler.getTileCellIndex(NdVector<dim>(worker.blockDomainIndexND()));

            workerTeam::makeLeader(worker)(
                [&]()
                {
                    isProcessedTileCell
                        = sweep == TileCellSweep::All || pb.getTileCell(linearTileIdx).needsShift();
                    if(isProcessedTileCell)
                    {
                        pb.getTileCell(linearTileIdx).clearShiftMark();
                    }
                });

            namespace accAlgorithms = acclib::particles::algorithm::acc;
            auto forEachPageInTileCell
                = accAlgorithms::makeVisitPage<accAlgorithms::Forward>(worker, pb, linearTileIdx);

            worker.sync();
            if(!isProcessedTileCell || !forEachPageInTileCell.hasPtcls())
                return;

            auto visitExchange = workerTeam::makeIndexSweep<exchangeCount>(worker);
            auto const neighborTileCellOf = [&](uint32_t const exchangeIdx)
            { return linearTileIdx + Mask::getNeighbourOffsets<dim>(exchangeIdx + 1); };

            auto newPtclInPageLane = workerTeam::makeWorkerVar<int32_t>(visitExchange, 0);

            visitExchange(
                [&](uint32_t const linearIdx, int32_t& newPtclInPage)
                {
                    PagePtr openPage;
                    uint32_t usedSlots = 0u;
                    auto const neighborTileCellIdx = neighborTileCellOf(linearIdx);
                    if(isValidTileCellIdx(T_Idx{neighborTileCellIdx}, numTileCellsWithGuard))
                    {
                        PagePtr scratchPage(pb.getLastPage(neighborTileCellIdx));

                        if(scratchPage.isValid())
                        {
                            uint32_t const particlesInPage = pb.getTileCell(neighborTileCellIdx).getSizeLastPage();
                            if(particlesInPage < pageCapacity)
                            {
                                newPtclInPage = -particlesInPage;
                                openPage = scratchPage;
                                usedSlots = particlesInPage;
                            }
                        }
                    }
                    destPages[linearIdx] = openPage;
                    destPages[linearIdx + exchangeCount] = PagePtr();
                    destPagesCounter[linearIdx] = usedSlots;
                },
                newPtclInPageLane);

            auto const reserveDestPages = [&](auto const& laneExecutor)
            {
                visitExchange(
                    [&](uint32_t const linearIdx)
                    {
                        if(destPagesCounter[linearIdx] > 0u)
                        {
                            auto const neighborTileCellIdx = neighborTileCellOf(linearIdx);
                            if(isValidTileCellIdx(T_Idx{neighborTileCellIdx}, numTileCellsWithGuard))
                            {
                                if(!destPages[linearIdx].isValid())
                                {
                                    PagePtr scratchPage(pb.getEmptyPage(laneExecutor));
                                    destPages[linearIdx] = scratchPage;
                                    pb.setAsLastPage(laneExecutor, scratchPage, neighborTileCellIdx);
                                }
                                if(destPagesCounter[linearIdx] > pageCapacity)
                                {
                                    PagePtr scratchPage(pb.getEmptyPage(laneExecutor));
                                    destPages[linearIdx + exchangeCount] = scratchPage;
                                    pb.setAsLastPage(laneExecutor, scratchPage, neighborTileCellIdx);
                                }
                            }
                        }
                    });
            };

            auto const advanceFullDestPages = [&]()
            {
                visitExchange(
                    [&](uint32_t const linearIdx, auto& newPtclInPage)
                    {
                        if(destPagesCounter[linearIdx] >= pageCapacity)
                        {
                            newPtclInPage += pageCapacity;
                            destPagesCounter[linearIdx] -= pageCapacity;
                            destPages[linearIdx] = destPages[linearIdx + exchangeCount];
                            destPages[linearIdx + exchangeCount] = PagePtr();
                        }
                    },
                    newPtclInPageLane);
            };

            worker.sync();

            forEachPageInTileCell(
                [&](auto const& laneExecutor, auto& pageIterLane)
                {
                    auto forEachParticleInPage = forEachPageInTileCell.lockstepVisit();

                    auto destParticleSlotLane
                        = workerTeam::makeWorkerVar<cellLocalId_t>(forEachParticleInPage, cellLocalId_t(INVALID_LOCAL_INDEX));

                    auto directionLane = forEachParticleInPage(
                        [&](uint32_t const idx, cellLocalId_t& destParticleSlot, auto const pageIter)
                        {
                            int direction = pageIter[idx % pageCapacity][multiplicityTag_] - 2;
                            if(direction >= 0)
                            {
                                destParticleSlot = alpaka::atomicAdd(
                                    laneExecutor.getAccelerator(),
                                    &(destPagesCounter[direction]),
                                    1u,
                                    ::alpaka::hierarchy::Threads{});
                            }
                            return direction;
                        },
                        destParticleSlotLane,
                        pageIterLane);

                    laneExecutor.sync();

                    reserveDestPages(laneExecutor);
                    laneExecutor.sync();

                    forEachParticleInPage(
                        [&](uint32_t const idx, auto& direction, auto& destParticleSlot, auto& pageIter)
                        {
                            if(destParticleSlot < pageCapacity * 2)
                            {
                                if(destParticleSlot >= pageCapacity)
                                {
                                    direction += exchangeCount;
                                    destParticleSlot -= pageCapacity;
                                }
                                auto dstPtcl = destPages[direction][destParticleSlot];
                                auto sourceRecord = pageIter[idx % pageCapacity];
                                dstPtcl[multiplicityTag_] = 1;
                                sourceRecord[multiplicityTag_] = 0;
                                auto dstFilteredPtcl = particles::operations::withoutAttributes<multiplicityTag>(dstPtcl);
                                dstFilteredPtcl = sourceRecord;
                            }
                        },
                        directionLane,
                        destParticleSlotLane,
                        pageIterLane);
                    laneExecutor.sync();

                    advanceFullDestPages();
                    laneExecutor.sync();
                });

            visitExchange(
                [&](uint32_t const idx, auto& newPtclInPage)
                {
                    newPtclInPage += destPagesCounter[idx];
                    if(newPtclInPage > 0)
                    {
                        auto const neighborTileCellIdx = neighborTileCellOf(idx);
                        if(isValidTileCellIdx(T_Idx{neighborTileCellIdx}, numTileCellsWithGuard))
                        {
                            auto& tileCell = pb.getTileCell(neighborTileCellIdx);
                            tileCell.setParticleTotal(tileCell.getParticleTotal() + newPtclInPage);
                        }
                    }
                },
                newPtclInPageLane);

            KernelCompactHoles{}(worker, pb, tiler);
        }

        template<typename T_Idx>
        DEVICE_INLINE static bool isValidTileCellIdx(T_Idx const& tilecellIdx, T_Idx const& numTileCells)
        {
            for(uint32_t d = 0; d < T_Idx::dim; d++)
                if((tilecellIdx[d] < 0) || (tilecellIdx[d] >= numTileCells[d]))
                    return false;
            return true;
        }
    };

    struct KernelPurgePtcls
    {
        template<typename T_PtclBoxView, typename T_Tiling, typename T_Executor>
        DEVICE_INLINE void operator()(T_Executor const& worker, T_PtclBoxView pb, T_Tiling const tiler) const
        {
            using namespace particles::operations;

            using PtclBoxView = T_PtclBoxView;
            using PageType = typename PtclBoxView::PageType;
            using PagePtr = typename PtclBoxView::PagePtr;

            constexpr uint32_t dim = T_Tiling::Dim;
            constexpr uint32_t pageCapacity = PtclBoxView::pageCapacity;

            NdVector<dim> const linearTileIdx = tiler.getTileCellIndex(NdVector<dim>(worker.blockDomainIndexND()));

            ACCLIB_SMEM(worker, frame, PagePtr);

            auto onlyLeader = workerTeam::makeLeader(worker);

            onlyLeader([&]() { frame = pb.getLastPage(linearTileIdx); });

            worker.sync();

            while(frame.isValid())
            {
                auto particleLoop = workerTeam::makeIndexSweep<pageCapacity>(worker);

                particleLoop(
                    [&](uint32_t const linearIdx)
                    {
                        auto particle = (frame[linearIdx]);
                        particle[multiplicityTag_] = 0;
                    });

                worker.sync();

                onlyLeader(
                    [&]()
                    {
                        frame = getPreviousPageAndDropLastPage(worker, pb, frame, linearTileIdx);
                    });
                worker.sync();
            }

            onlyLeader(
                [&]()
                {
                    pb.getTileCell(linearTileIdx).setParticleTotal(0);
                });
        }
    };

    struct GuardToBufferCopyKernel
    {
        template<typename T_PtclBox, typename T_ExchangeElem, typename T_Tiling, typename T_Executor>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_PtclBox pb,
            ExchangePutBox<exchangeIndex_t, T_ExchangeElem, T_Tiling::Dim - 1> exchangeView,
            T_Tiling const tiler) const
        {
            using namespace particles::operations;

            ACCLIB_CONSTEXPR_CAPTURE uint32_t dim = T_Tiling::Dim;
            constexpr uint32_t pageCapacity = T_PtclBox::pageCapacity;

            using PagePtr = typename T_PtclBox::PagePtr;

            NdVector<dim> const linearTileIdx = tiler.getTileCellIndex(NdVector<dim>(worker.blockDomainIndexND()));

            ACCLIB_SMEM(worker, numPtcls, int);
            ACCLIB_SMEM(worker, frame, PagePtr);

            ACCLIB_SMEM(worker, exchangeSlab, ContiguousSliceView<T_ExchangeElem>);

            ACCLIB_SMEM(worker, allPtclsCopied, bool);

            auto onlyLeader = workerTeam::makeLeader(worker);
            auto particleLoop = workerTeam::makeIndexSweep<pageCapacity>(worker);

            auto const packOccupiedSlots = [&]()
            {
                return particleLoop(
                    [&](uint32_t const idx)
                    {
                        cellLocalId_t packedIdx = INVALID_LOCAL_INDEX;
                        if(frame[idx][multiplicityTag_] == 1)
                        {
                            packedIdx = kernel::concurrentIncrement(worker, &numPtcls, ::alpaka::hierarchy::Threads{});
                        }
                        return packedIdx;
                    });
            };

            auto const reserveExchangeSlab = [&]()
            {
                exchangeSlab = exchangeView.reserveN(
                    worker,
                    ::alpaka::hierarchy::Blocks{},
                    numPtcls,
                    NdVectorOperations<dim>::reduce(linearTileIdx, tiler.getExchangeDirection()));
                if(exchangeSlab.getSize() < numPtcls)
                    allPtclsCopied = false;
            };

            auto const copyPackedPtcls = [&](auto const& exchangeHoleIdxLane)
            {
                particleLoop(
                    [&](uint32_t const idx, auto const exchangeHoleIdx)
                    {
                        if(exchangeHoleIdx != cellLocalId_t(INVALID_LOCAL_INDEX) && exchangeHoleIdx < exchangeSlab.getSize())
                        {
                            auto ptclDest = exchangeSlab[exchangeHoleIdx][0];
                            auto ptclSrc = frame[idx];
                            ptclDest = ptclSrc;
                            ptclSrc[multiplicityTag_] = 0;
                        }
                    },
                    exchangeHoleIdxLane);
            };

            auto const releaseCopiedPage = [&]()
            {
                if(allPtclsCopied)
                    frame = getPreviousPageAndDropLastPage(worker, pb, frame, linearTileIdx);
            };

            onlyLeader(
                [&]()
                {
                    allPtclsCopied = true;
                    frame = pb.getLastPage(linearTileIdx);
                });

            worker.sync();

            while(frame.isValid() && allPtclsCopied)
            {
                onlyLeader([&]() { numPtcls = 0; });

                worker.sync();

                auto exchangeHoleIdxLane = packOccupiedSlots();

                worker.sync();

                if(numPtcls > 0)
                {
                    onlyLeader(reserveExchangeSlab);

                    worker.sync();

                    copyPackedPtcls(exchangeHoleIdxLane);
                    worker.sync();
                }

                onlyLeader(releaseCopiedPage);

                worker.sync();
            }
            onlyLeader(
                [&]()
                {
                    pb.getTileCell(linearTileIdx).setParticleTotal(0);
                });
        }
    };

    struct KernelInsertPtcls
    {
        template<typename T_PtclBox, typename T_ExchangeElem, typename T_Tiling, typename T_Executor>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_PtclBox pb,
            ExchangeTakeBox<exchangeIndex_t, T_ExchangeElem, T_Tiling::Dim - 1> exchangeView,
            T_Tiling const tiler) const
        {
            ACCLIB_CONSTEXPR_CAPTURE uint32_t dim = T_Tiling::Dim;
            constexpr uint32_t pageCapacity = T_PtclBox::pageCapacity;

            using PagePtr = typename T_PtclBox::PagePtr;

            ACCLIB_SMEM(worker, frame, PagePtr);
            ACCLIB_SMEM(worker, entryCount, uint32_t);
            ACCLIB_SMEM(worker, exchangeSlab, ContiguousSliceView<T_ExchangeElem>);

            auto onlyLeader = workerTeam::makeLeader(worker);

            auto compressedTileCellIdxLane = workerTeam::makeWorkerVar<NdVector<dim - 1>>(onlyLeader);

            auto const openIncomingSlab = [&](auto& compressedTileCellIdx)
            {
                exchangeSlab = exchangeView.get(compressedTileCellIdx, worker.blockDomainIndexND().x());
                entryCount = exchangeSlab.getSize();
                if(entryCount > 0u)
                {
                    frame = pb.getEmptyPage(worker);
                }
            };

            auto const attachToTileCell = [&](auto const compressedTileCellIdx)
            {
                if(entryCount > 0u)
                {
                    NdVector<dim> dstTileCell = NdVectorOperations<dim - 1>::extend(
                        compressedTileCellIdx,
                        tiler.getExchangeDirection(),
                        tiler.getGridTileCells(),
                        tiler.getGuardingTileCells());

                    pb.setAsLastPage(worker, frame, dstTileCell);
                }
            };

            onlyLeader(openIncomingSlab, compressedTileCellIdxLane);

            worker.sync();

            fillPageFromSlab(workerTeam::makeIndexSweep<pageCapacity>(worker), frame, exchangeSlab, entryCount);

            worker.sync();

            onlyLeader(attachToTileCell, compressedTileCellIdxLane);
        }

        template<typename T_Sweep, typename T_PagePtr, typename T_Slab>
        DEVICE_INLINE static void fillPageFromSlab(
            T_Sweep const& particleLoop,
            T_PagePtr& page,
            T_Slab& exchangeSlab,
            uint32_t const entryCount)
        {
            particleLoop(
                [&](uint32_t const linearIdx)
                {
                    if(linearIdx < entryCount)
                    {
                        auto ptclDestFull = page[linearIdx];
                        ptclDestFull[multiplicityTag_] = 1;
                        auto ptclSrc = exchangeSlab[linearIdx][0];
                        auto ptclDest = particles::operations::withoutAttributes<multiplicityTag>(ptclDestFull);
                        ptclDest = ptclSrc;
                    }
                });
        }
    };

}
