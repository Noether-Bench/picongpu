
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/attribute/Constexpr.hpp"
#include "acclib/workerTeam.hpp"
#include "acclib/workerTeam/Config.hpp"
#include "acclib/workerTeam/IndexSweep.hpp"
#include "acclib/mappings/kernel/AreaTiling.hpp"
#include "acclib/particles/algorithm/detail/IndexSweep.hpp"
#include "acclib/particles/page_types.hpp"
#include "acclib/traits/WorkerCountOf.hpp"

#include <cstdint>
#include <type_traits>
#include <utility>

namespace acclib::particles::algorithm
{
    namespace acc
    {
        template<bool T_reverse>
        struct PageOrder
        {
            template<typename T_PtclBox>
            DEVICE_INLINE static auto pickFirstPage(T_PtclBox& pb, NdVector<T_PtclBox::Dim> const& linearTileIdx)
            {
                if constexpr(T_reverse)
                    return pb.getLastPage(linearTileIdx);
                else
                    return pb.getFirstPage(linearTileIdx);
            }

            template<typename T_PtclBox>
            DEVICE_INLINE static auto next(T_PtclBox& pb, typename T_PtclBox::PagePtr const& pagePtr)
            {
                if constexpr(T_reverse)
                    return pb.getPreviousPage(pagePtr);
                else
                    return pb.getNextPage(pagePtr);
            }

            template<typename T_Visit>
            DEVICE_INLINE static auto createLane(T_Visit& forEachParticleInPage)
            {
                if constexpr(T_reverse)
                    return workerTeam::makeWorkerVar<cellLocalId_t>(forEachParticleInPage, cellLocalId_t(0u));
                else
                    return workerTeam::makeWorkerVar<uint32_t>(forEachParticleInPage, 0u);
            }
        };

        using Forward = PageOrder<false>;
        using Reverse = PageOrder<true>;

        template<typename T_AccessKind, typename T_Traversal, typename T_PtclBox, typename T_Executor>
        class VisitPtcl
        {
        private:
            static constexpr uint32_t dim = T_PtclBox::Dim;

            static constexpr uint32_t pageCapacity = T_PtclBox::pageCapacity;
            static constexpr uint32_t numWorkers = T_Executor::numWorkers();

            static constexpr uint32_t pageDistance = (numWorkers + pageCapacity - 1u) / pageCapacity;

            static constexpr bool reverseOrder = std::is_same_v<Reverse, T_Traversal>;
            static constexpr bool forwardOrder = std::is_same_v<Forward, T_Traversal>;

            using VisitPtclInPage = workerTeam::traits::MakeIndexSweep_t<T_Executor, pageCapacity * pageDistance, 1>;

            NdVector<dim> const m_tileCellIdx;
            VisitPtclInPage const forEachParticleInPage;
            T_PtclBox m_ptclBox;

        public:
            DEVICE_INLINE auto lockstepVisit() const
            {
                return forEachParticleInPage;
            }

            DEVICE_INLINE VisitPtcl(
                T_Executor const& worker,
                T_PtclBox const& speciesBox,
                NdVector<dim> const& linearTileIdx)
                : m_tileCellIdx(linearTileIdx)
                , forEachParticleInPage(worker)
                , m_ptclBox(speciesBox)
            {
            }

            template<typename T_Callable>
            DEVICE_INLINE void operator()(T_Callable&& perFilterOperation) const
            {
                auto const worker = forEachParticleInPage.acquireWorker();
                if constexpr(numWorkers > pageCapacity)
                {
                    ACCLIB_CASSERT_MSG(
                        __number_of_workers_must_be_either_less_or_a_multiple_of_framesize,
                        (numWorkers % pageCapacity) == 0);
                }

                static_assert(reverseOrder || forwardOrder, "Unsupported order policy");

                auto& tileCell = m_ptclBox.getTileCell(m_tileCellIdx);
                uint32_t const numParticlesInTileCell = tileCell.getParticleTotal();

                if(numParticlesInTileCell == 0)
                    return;

                auto pageCursorLane = T_Traversal::createLane(forEachParticleInPage);

                auto pagePtrLane = seekStartPages(tileCell, pageCursorLane);

                do
                {
                    if constexpr(std::is_same_v<T_AccessKind, detail::ApplyPtclFunctor>)
                    {
                        forEachParticleInPage(
                            [&](uint32_t const linearIdx, auto const& pagePtr, auto const pageCursor)
                            {
                                auto const ptclInPageIdx = linearIdx % pageCapacity;

                                auto particle = pagePtr[ptclInPageIdx];
                                if constexpr(reverseOrder)
                                {
                                    bool const isOccupiedSlot = ptclInPageIdx < pageCursor;
                                    if(!isOccupiedSlot)
                                        particle.clearHandle();
                                }
                                else if constexpr(forwardOrder)
                                {
                                    uint32_t const ptclIdxInTileCell = pageCursor + linearIdx;
                                    bool const isOccupiedSlot = ptclIdxInTileCell < numParticlesInTileCell;
                                    if(!isOccupiedSlot)
                                        particle.clearHandle();
                                }


                                constexpr bool yieldsVoid
                                    = std::is_void_v<decltype(perFilterOperation(worker, particle))>;
                                ACCLIB_CASSERT_MSG(__unaryParticleFunctor_must_return_void, yieldsVoid);
                                if(particle.isHandleLive())
                                {
                                    auto particleVisitor
                                        = detail::makePtclFunctorInterface(std::forward<T_Callable>(perFilterOperation));
                                    particleVisitor(worker, particle);
                                }
                            },
                            pagePtrLane,
                            pageCursorLane);
                    }
                    else if constexpr(std::is_same_v<T_AccessKind, detail::ApplyPageFunctor>)
                    {
                        auto pageFunctor = detail::makePageFunctorInterface(std::forward<T_Callable>(perFilterOperation));
                        pageFunctor(worker, pagePtrLane);
                    }
                } while(advancePages(pagePtrLane, pageCursorLane));
            }

            template<typename T_TileCell, typename T_CursorLane>
            DEVICE_INLINE auto seekStartPages(T_TileCell const& tileCell, T_CursorLane& pageCursorLane) const
            {
                return forEachParticleInPage(
                    [&](uint32_t const idx, auto& pageCursor)
                    {
                        auto frame = T_Traversal::pickFirstPage(m_ptclBox, m_tileCellIdx);

                        if constexpr(reverseOrder)
                        {
                            if(frame.isValid())
                                pageCursor = tileCell.getSizeLastPage();
                        }

                        if constexpr(pageDistance > 1)
                        {
                            uint32_t const skipPages = idx / pageCapacity;
                            for(uint32_t skipped = 0u; skipped < skipPages && frame.isValid(); ++skipped)
                                frame = T_Traversal::next(m_ptclBox, frame);
                            if constexpr(reverseOrder)
                                pageCursor = skipPages != 0 ? pageCapacity : pageCursor;
                        }
                        return frame;
                    },
                    pageCursorLane);
            }

            template<typename T_PagePtrLane, typename T_CursorLane>
            DEVICE_INLINE bool advancePages(T_PagePtrLane& pagePtrLane, T_CursorLane& pageCursorLane) const
            {
                bool pagesRemain = false;

                forEachParticleInPage(
                    [&](uint32_t const idx, auto& pagePtr, auto& pageCursor)
                    {
                        if constexpr(reverseOrder)
                            pageCursor = pageCapacity;
                        else if constexpr(forwardOrder)
                            pageCursor += pageCapacity * pageDistance;

                        for(uint32_t step = 0u; step < pageDistance && pagePtr.isValid(); ++step)
                            pagePtr = T_Traversal::next(m_ptclBox, pagePtr);

                        pagesRemain = pagesRemain || pagePtr.isValid();
                    },
                    pagePtrLane,
                    pageCursorLane);

                return pagesRemain;
            }

            DEVICE_INLINE bool hasPtcls() const
            {
                return numPtcls() != 0u;
            }

            DEVICE_INLINE uint32_t numPtcls() const
            {
                auto const& tileCell = m_ptclBox.getTileCell(m_tileCellIdx);
                return tileCell.getParticleTotal();
            }
        };

        template<typename T_Executor, typename T_PtclBox>
        DEVICE_INLINE auto makeIndexSweep(
            T_Executor const& worker,
            T_PtclBox const& speciesBox,
            NdVector<T_PtclBox::Dim> const& linearTileIdx)
        {
            return VisitPtcl<detail::ApplyPtclFunctor, Reverse, T_PtclBox, T_Executor>(
                worker,
                speciesBox,
                linearTileIdx);
        }

        template<typename T_Traversal, typename T_PtclBox, typename T_Executor>
        DEVICE_INLINE auto makeVisitPage(
            T_Executor const& worker,
            T_PtclBox const& speciesBox,
            NdVector<T_PtclBox::Dim> const& linearTileIdx)
        {
            return VisitPtcl<detail::ApplyPageFunctor, T_Traversal, T_PtclBox, T_Executor>(
                worker,
                speciesBox,
                linearTileIdx);
        }

        template<typename T_Traversal, typename T_PtclBox, typename T_Executor>
        DEVICE_INLINE auto makeIndexSweep(
            T_Executor const& worker,
            T_PtclBox const& speciesBox,
            NdVector<T_PtclBox::Dim> const& linearTileIdx)
        {
            return VisitPtcl<detail::ApplyPtclFunctor, T_Traversal, T_PtclBox, T_Executor>(
                worker,
                speciesBox,
                linearTileIdx);
        }


        namespace detail
        {
            struct KernelVisitPtcl
            {
                template<typename T_Executor, typename T_PtclBox, typename T_Tiling, typename T_Callable>
                DEVICE_INLINE void operator()(T_Executor const& worker, T_PtclBox pb, T_Tiling const tiler, T_Callable functor)
                    const
                {
                    constexpr uint32_t dim = T_PtclBox::Dim;

                    NdVector<dim> const linearTileIdx(
                        tiler.getTileCellIndex(NdVector<dim>(worker.blockDomainIndexND())));

                    auto particleLoop = makeIndexSweep(worker, pb, linearTileIdx);

                    if(!particleLoop.hasPtcls())
                        return;

                    NdVector<dim> const localTileOffset = linearTileIdx - tiler.getGuardingTileCells();

                    auto boundFunctor = functor(worker, localTileOffset);

                    particleLoop(boundFunctor);
                }
            };

        }
    }


    template<typename T_ParticleGroup, typename T_Callable, typename T_RegionTilerFactory>
    HOST_INLINE void visitPtcls(T_ParticleGroup&& species, T_Callable functor, T_RegionTilerFactory const& regionTilerFactory)
    {
        auto const tiler = regionTilerFactory(species.cellDescriptor());
        ACCLIB_LOCKSTEP_KERNEL(acc::detail::KernelVisitPtcl{})
            .config(tiler.launchGridExtent(), species)(species.getDevicePtclBox(), tiler, std::move(functor));
    }

    template<uint32_t T_region, typename T_ParticleGroup, typename T_Callable>
    HOST_INLINE void visitPtcls(T_ParticleGroup&& species, T_Callable functor)
    {
        auto const regionTilerFactory = AreaTilerFactory<T_region>{};
        visitPtcls(species, functor, regionTilerFactory);
    }


}
