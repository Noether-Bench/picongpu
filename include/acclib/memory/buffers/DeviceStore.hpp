
#pragma once

#include "acclib/assert.hpp"
#include "acclib/dimensions/NdVector.hpp"
#include "acclib/eventHub/tasks/Factory.hpp"
#include "acclib/memory/Array.hpp"
#include "acclib/memory/boxes/DataAccessor.hpp"
#include "acclib/memory/buffers/Buffer.hpp"
#include "acclib/types.hpp"

#include <memory>

namespace acclib
{
    class JobTicket;

    template<class T_Item, unsigned T_spaceDim>
    class HostStore;

    template<class T_Item, unsigned T_spaceDim>
    class Buffer;

    template<class T_Item, unsigned T_spaceDim>
    class DeviceStore : public Buffer<T_Item, T_spaceDim>
    {
        using BufferType = ::alpaka::Buf<AcceleratorDevice, T_Item, DimensionTag<AXES1>, BufferIndexType>;
        using PtrView = alpaka::ViewPlainPtr<AcceleratorDevice, T_Item, DimensionTag<T_spaceDim>, BufferIndexType>;
        using ActiveCountDevice = ::alpaka::Buf<AcceleratorDevice, size_t, DimensionTag<AXES1>, BufferIndexType>;

        void allocActiveCountDevice()
        {
            activeCountDevice.emplace(
                alpaka::allocBuf<size_t, BufferIndexType>(
                    manager::Device<AcceleratorDevice>::get().current(),
                    MemSpace<AXES1>(1).toMemoryIndexVec()));
        }

    public:
        using FieldViewType = typename Buffer<T_Item, T_spaceDim>::FieldViewType;
        std::optional<BufferType> devBuffer;
        std::optional<PtrView> view;
        std::optional<ActiveCountDevice> activeCountDevice;

        using FlatView1D = ::alpaka::ViewPlainPtr<AcceleratorDevice, T_Item, DimensionTag<AXES1>, BufferIndexType>;

        FlatView1D asFlatView()
        {
            auto numElements = this->size();
            eventHub::beginOperation(IJob::TASK_ACCELERATOR);
            return FlatView1D(
                alpaka::getPtrNative(*view),
                alpaka::getDev(*devBuffer),
                MemSpace<AXES1>(numElements).toMemoryIndexVec());
        }

        FlatView1D asFlatViewPrefix(size_t const numElements)
        {
            ACCLIB_ASSERT(numElements < this->size());
            eventHub::beginOperation(IJob::TASK_ACCELERATOR);
            return FlatView1D(
                alpaka::getPtrNative(*view),
                alpaka::getDev(*devBuffer),
                MemSpace<AXES1>(numElements).toMemoryIndexVec());
        }

        PtrView getPtrView() const
        {
            eventHub::beginOperation(IJob::TASK_ACCELERATOR);
            return *view;
        }

        DeviceStore(MemSpace<T_spaceDim> const& size, bool withDeviceCounter = false)
            : Buffer<T_Item, T_spaceDim>(size)
            , devBuffer(
                  alpaka::allocBuf<T_Item, BufferIndexType>(
                      manager::Device<AcceleratorDevice>::get().current(),
                      MemSpace<AXES1>(size.componentProduct()).toMemoryIndexVec()))
        {
            MemSpace<T_spaceDim> pitchInBytes;
            pitchInBytes.x() = sizeof(T_Item);
            for(uint32_t d = 1u; d < T_spaceDim; ++d)
                pitchInBytes[d] = pitchInBytes[d - 1u] * size[d - 1u];
            view.emplace(PtrView(
                alpaka::getPtrNative(*devBuffer),
                alpaka::getDev(*devBuffer),
                size.toMemoryIndexVec(),
                pitchInBytes.toMemoryIndexVec()));

            if(withDeviceCounter)
            {
                allocActiveCountDevice();
            }
            this->applySize(size.componentProduct());
            this->isPackedMemory = true;
            reset(false);
        }

        DeviceStore(
            DeviceStore<T_Item, T_spaceDim>& source,
            MemSpace<T_spaceDim> size,
            MemSpace<T_spaceDim> offset,
            bool withDeviceCounter = false)
            : Buffer<T_Item, T_spaceDim>(size)
            , devBuffer(source.devBuffer)
        {
            auto subView = createSubView(*source.view, size.toMemoryIndexVec(), offset.toMemoryIndexVec());
            view.emplace(PtrView(
                alpaka::getPtrNative(subView),
                alpaka::getDev(subView),
                alpaka::getExtents(subView),
                alpaka::getPitchesInBytes(subView)));
            if(withDeviceCounter)
            {
                allocActiveCountDevice();
            }
            this->applySize(size.componentProduct());
            this->isPackedMemory = T_spaceDim == AXES1;
            reset(true);
        }

        ~DeviceStore() override
        {
            eventHub::beginOperation(IJob::TASK_ACCELERATOR);
            eventHub::beginOperation(IJob::TASK_CPU);
        }

        void reset(bool keepData = true) override
        {
            this->applySize(Buffer<T_Item, T_spaceDim>::maxExtentND().componentProduct());

            eventHub::beginOperation(IJob::TASK_ACCELERATOR);
            if(!keepData)
            {
                memory::Array<uint8_t, sizeof(T_Item)> tmp(uint8_t{0});
                setValue(*reinterpret_cast<T_Item*>(tmp.data()));
            }
        }

        T_Item* data() override
        {
            eventHub::beginOperation(IJob::TASK_ACCELERATOR);
            ACCLIB_ASSERT_MSG(this->isPacked(), "Memory must be contiguous!");
            return alpaka::getPtrNative(*view);
        }

        FieldViewType getAccessor() override
        {
            auto pitchBytes = MemSpace<T_spaceDim>(getPitchesInBytes(*view));
            eventHub::beginOperation(IJob::TASK_ACCELERATOR);
            return FieldViewType(PitchedAccessor<T_Item, T_spaceDim>(alpaka::getPtrNative(*view), pitchBytes));
        }

        bool hasActiveCountOnDevice() const
        {
            return activeCountDevice.has_value();
        }

        ActiveCountDevice activeCountOnDevice()
        {
            eventHub::beginOperation(IJob::TASK_ACCELERATOR);
            if(!hasActiveCountOnDevice())
            {
                throw std::runtime_error("Buffer has no size on device!, currentSize is only stored on host side.");
            }
            return activeCountDevice.value();
        }

        typename Buffer<T_Item, T_spaceDim>::ActiveCountHost hostActiveCount()
        {
            eventHub::beginOperation(IJob::TASK_CPU);
            return this->activeCountHost;
        }

        size_t size() override
        {
            if(hasActiveCountOnDevice())
            {
                eventHub::openTransaction(eventHub::currentTransactionEvent());
                Environment<>::get().Factory().spawnReadSizeJob(*this);
                eventHub::closeTransaction().awaitTaskDone();
            }

            return Buffer<T_Item, T_spaceDim>::size();
        }

        void applySize(size_t const newSize) override
        {
            Buffer<T_Item, T_spaceDim>::applySize(newSize);

            if(hasActiveCountOnDevice())
            {
                Environment<>::get().Factory().spawnWriteSizeJob(*this, newSize);
            }
        }

        void uploadFrom(HostStore<T_Item, T_spaceDim>& other)
        {
            Environment<>::get().Factory().spawnCopyJob(other, *this);
        }

        void uploadFrom(DeviceStore<T_Item, T_spaceDim>& other)
        {
            Environment<>::get().Factory().spawnCopyJob(other, *this);
        }

        void setValue(T_Item const& value) override
        {
            Environment<>::get().Factory().spawnFillJob(*this, value);
        };

        auto deviceActiveCount()
        {
            eventHub::beginOperation(IJob::TASK_ACCELERATOR);
            return activeCountDevice.value();
        }

        typename Buffer<T_Item, T_spaceDim>::RawSpan getCPtrActiveCount() final
        {
            ACCLIB_ASSERT_MSG(this->isPacked(), "Memory must be contiguous!");
            size_t const size = this->size();
            eventHub::beginOperation(IJob::TASK_ACCELERATOR);
            return {alpaka::getPtrNative(*view), size};
        }

        typename Buffer<T_Item, T_spaceDim>::RawSpan getCPtrAllocated() final
        {
            ACCLIB_ASSERT_MSG(this->isPacked(), "Memory must be contiguous!");
            eventHub::beginOperation(IJob::TASK_ACCELERATOR);
            size_t const size = this->maxExtentND().componentProduct();
            return {alpaka::getPtrNative(*view), size};
        }
    };

    template<class T_Item, unsigned T_spaceDim>
    HOST_INLINE std::unique_ptr<DeviceStore<T_Item, T_spaceDim>> cloneOnDevice(DeviceStore<T_Item, T_spaceDim>& source)
    {
        auto result = std::make_unique<DeviceStore<T_Item, T_spaceDim>>(source.maxExtentND());
        result->uploadFrom(source);
        eventHub::currentTransactionEvent().awaitTaskDone();
        return result;
    }

}
