
#pragma once

#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
#    include <mallocMC/mallocMC.hpp>
#endif
#include "acclib/dimensions/NdVector.hpp"
#include "acclib/workerTeam.hpp"
#include "acclib/memory/boxes/DataAccessor.hpp"
#include "acclib/memory/boxes/PitchedAccessor.hpp"
#include "acclib/particles/Identifier.hpp"
#include "acclib/particles/page_types.hpp"
#include "acclib/particles/memory/dataRecords/PagePointer.hpp"
#include "acclib/particles/memory/dataRecords/TileCell.hpp"

#include <acclib/verify.hpp>

#include <new>

namespace acclib
{
    template<class T_Page, typename T_AllocHandle, typename T_TileSize, unsigned DIM>
    class ParticleStoreView : protected DataAccessor<PitchedAccessor<TileCell<T_Page, T_TileSize>, DIM>>
    {
    private:
        ACCLIB_ALIGN(m_deviceAllocatorRef, T_AllocHandle);
        ACCLIB_ALIGN(hostSideAddrOffset, int64_t) { 0 };

    public:
        using PageType = T_Page;
        using PagePtr = PagePointer<PageType>;
        using TileCellType = TileCell<PageType, T_TileSize>;
        using BaseType = DataAccessor<PitchedAccessor<TileCell<PageType, T_TileSize>, DIM>>;
        using TileCellSize = T_TileSize;
        using DeviceAllocatorRef = T_AllocHandle;

        static constexpr uint32_t pageCapacity = PageType::SlotCount::value;
        static constexpr uint32_t Dim = DIM;

        HOST_DEVICE_INLINE ParticleStoreView() = default;

        HOST_DEVICE_INLINE ParticleStoreView(
            DataAccessor<PitchedAccessor<TileCellType, DIM>> const& tileCells,
            DeviceAllocatorRef const& dynamicHeap)
            : BaseType(tileCells)
            , m_deviceAllocatorRef(dynamicHeap)

        {
        }

        HOST_DEVICE_INLINE ParticleStoreView(
            DataAccessor<PitchedAccessor<TileCellType, DIM>> const& tileCells,
            DeviceAllocatorRef const& dynamicHeap,
            int64_t heapOffset)
            : BaseType(tileCells)
            , m_deviceAllocatorRef(dynamicHeap)
            , hostSideAddrOffset(heapOffset)
        {
        }

        template<typename T_Executor>
        DEVICE_INLINE PagePtr getEmptyPage(T_Executor const& worker)
        {
            int const maxRetries = 13;
            PageType* page = nullptr;
            for(int attemptIdx = 0; page == nullptr && attemptIdx < maxRetries; ++attemptIdx)
                page = allocatePage(worker);

            ACCLIB_DEVICE_VERIFY_MSG(page != nullptr, "Error: Out of device heap memory in %s:%u\n", __FILE__, __LINE__);

            if(page != nullptr)
            {
                clearSlots(*page);
                alpaka::mem_fence(worker.getAccelerator(), alpaka::memory_scope::Block{});
            }
            return PagePtr(page);
        }

    private:
        template<typename T_Executor>
        DEVICE_INLINE PageType* allocatePage([[maybe_unused]] T_Executor const& worker)
        {
#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
            return (PageType*) m_deviceAllocatorRef.malloc(worker.getAccelerator(), sizeof(PageType));
#else
            return new(std::nothrow) PageType;
#endif
        }

        template<typename T_Executor>
        DEVICE_INLINE void releasePage([[maybe_unused]] T_Executor const& worker, PageType* page)
        {
#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
            m_deviceAllocatorRef.free(worker.getAccelerator(), (void*) page);
#else
            delete(page);
#endif
        }

        DEVICE_INLINE static void clearSlots(PageType& page)
        {
            for(int i = 0; i < static_cast<int>(PageType::pageCapacity); ++i)
                page[i][multiplicityTag_] = 0;
        }

    public:
        template<typename T_Executor>
        DEVICE_INLINE void removePage(T_Executor const& worker, PagePtr& frame)
        {
            releasePage(worker, frame.ptr);
            frame.ptr = nullptr;
        }

        HOST_DEVICE_INLINE
        PagePtr mapPtr(PagePtr devPtr) const
        {
#if (ACCLIB_DEVICE_COMPILE == 1)
            return devPtr;
#else
            int64_t appliedOffset = hostSideAddrOffset * static_cast<int64_t>(devPtr.ptr != nullptr);
            return PagePtr(reinterpret_cast<PageType*>(reinterpret_cast<char*>(devPtr.ptr) - appliedOffset));
#endif
        }

        HOST_DEVICE_INLINE PagePtr getNextPage(PagePtr const& frame) const
        {
            return mapPtr(frame->nextPage.ptr);
        }

        HOST_DEVICE_INLINE PagePtr getPreviousPage(PagePtr const& frame) const
        {
            return mapPtr(frame->previousPage.ptr);
        }

        HOST_DEVICE_INLINE PagePtr getLastPage(NdVector<DIM> const& idx) const
        {
            return mapPtr(getTileCell(idx).LastPagePtr());
        }

        HOST_DEVICE_INLINE PagePtr getFirstPage(NdVector<DIM> const& idx) const
        {
            return mapPtr(getTileCell(idx).FirstPagePtr());
        }

        template<typename T_Executor>
        DEVICE_INLINE void setAsFirstPage(T_Executor const& worker, PagePtr& frame, NdVector<DIM> const& idx)
        {
            linkAtTileEnd<true>(worker, frame, idx);
        }

        template<typename T_Executor>
        DEVICE_INLINE void setAsLastPage(T_Executor const& worker, PagePointer<PageType>& frame, NdVector<DIM> const& idx)
        {
            linkAtTileEnd<false>(worker, frame, idx);
        }

        template<typename T_Executor>
        DEVICE_INLINE bool removeLastPage(T_Executor const& worker, NdVector<DIM> const& idx)
        {
            PagePtr last(getTileCell(idx).lastPagePtr);
            if(!last.isValid())
                return false;

            bool const hasPrevious = unlinkLastPage(last, idx);
            removePage(worker, last);
            return hasPrevious;
        }

    private:
        DEVICE_INLINE bool unlinkLastPage(PagePtr const& last, NdVector<DIM> const& idx)
        {
            PagePtr prev(last->previousPage);
            if(!prev.isValid())
            {
                getTileCell(idx).firstPagePtr = nullptr;
                getTileCell(idx).lastPagePtr = nullptr;
                return false;
            }

            prev->nextPage = PagePtr();
            getTileCell(idx).lastPagePtr = prev.ptr;
            return true;
        }

        template<bool T_atFront, typename T_Executor>
        DEVICE_INLINE void linkAtTileEnd(T_Executor const& worker, PagePtr& frame, NdVector<DIM> const& idx)
        {
            PageType** endRawPtr = T_atFront ? &(getTileCell(idx).firstPagePtr) : &(getTileCell(idx).lastPagePtr);
            auto& outerLink = T_atFront ? frame->previousPage : frame->nextPage;
            auto& innerLink = T_atFront ? frame->nextPage : frame->previousPage;

            outerLink = PagePtr();
            innerLink = PagePtr(*endRawPtr);

            PagePtr oldEndPtr = publishTileEnd(worker, endRawPtr, frame);

            innerLink = oldEndPtr;
            if(oldEndPtr.isValid())
            {
                if constexpr(T_atFront)
                    oldEndPtr->previousPage = frame;
                else
                    oldEndPtr->nextPage = frame;
            }
            else if constexpr(T_atFront)
                getTileCell(idx).lastPagePtr = frame.ptr;
            else
                getTileCell(idx).firstPagePtr = frame.ptr;
        }

        template<typename T_Executor>
        DEVICE_INLINE PagePtr publishTileEnd(T_Executor const& worker, PageType** endRawPtr, PagePtr const& frame)
        {
            alpaka::mem_fence(worker.getAccelerator(), alpaka::memory_scope::Device{});

            return PagePtr((PageType*) alpaka::atomicExch(
                worker.getAccelerator(),
                (unsigned long long int*) endRawPtr,
                (unsigned long long int) frame.ptr,
                ::alpaka::hierarchy::Grids{}));
        }

    public:
        HOST_DEVICE_INLINE decltype(auto) getTileCell(NdVector<DIM> idx) const
        {
            return BaseType::operator()(idx);
        }

        HOST_DEVICE_INLINE decltype(auto) getTileCell(NdVector<DIM> idx)
        {
            return BaseType::operator()(idx);
        }
    };

    namespace workerTeam::traits
    {
        template<class T_Page, typename T_AllocHandle, typename T_TileSize, unsigned T_spaceDim>
        struct DeriveBlockConfig<ParticleStoreView<T_Page, T_AllocHandle, T_TileSize, T_spaceDim>> : std::true_type
        {
            static constexpr uint32_t pageCapacity
                = ParticleStoreView<T_Page, T_AllocHandle, T_TileSize, T_spaceDim>::PageType::pageCapacity;
            using type = LockstepBlockSpec<math::CT::UInt32<pageCapacity>>;
        };
    }

}
