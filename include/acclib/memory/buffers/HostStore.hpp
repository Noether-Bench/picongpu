
#pragma once

#include "acclib/backendHelper/Device.hpp"
#include "acclib/backendHelper/acc.hpp"
#include "acclib/assert.hpp"
#include "acclib/dimensions/NdVector.hpp"
#include "acclib/eventHub/eventHub.hpp"
#include "acclib/eventHub/tasks/Factory.hpp"
#include "acclib/memory/boxes/DataAccessorDim1.hpp"
#include "acclib/memory/boxes/PitchedAccessor.hpp"
#include "acclib/memory/buffers/Buffer.hpp"

namespace acclib
{
    class JobTicket;

    template<class TYPE, unsigned DIM>
    class DeviceStore;

    template<class TYPE, unsigned DIM>
    class Buffer;

    template<typename T_Item, uint32_t T_spaceDim>
    class HostStore : public Buffer<T_Item, T_spaceDim>
    {
        using BufferType = ::alpaka::Buf<CpuDevice, T_Item, DimensionTag<AXES1>, BufferIndexType>;
        using PtrView = alpaka::ViewPlainPtr<CpuDevice, T_Item, DimensionTag<T_spaceDim>, BufferIndexType>;

    public:
        using FieldViewType = typename Buffer<T_Item, T_spaceDim>::FieldViewType;
        BufferType hostBuffer;
        PtrView view;

        using FlatView1D = ::alpaka::ViewPlainPtr<CpuDevice, T_Item, DimensionTag<AXES1>, BufferIndexType>;

        FlatView1D asFlatView()
        {
            auto numElements = this->size();
            eventHub::beginOperation(IJob::TASK_CPU);
            return FlatView1D(
                alpaka::getPtrNative(view),
                alpaka::getDev(hostBuffer),
                MemSpace<AXES1>(numElements).toMemoryIndexVec());
        }

        PtrView getPtrView() const
        {
            eventHub::beginOperation(IJob::TASK_CPU);
            return view;
        }

        HostStore(MemSpace<T_spaceDim> size)
            : Buffer<T_Item, T_spaceDim>(size)
            , hostBuffer(
                  alpaka::allocMappedBufIfSupported<T_Item, BufferIndexType>(
                      manager::Device<CpuDevice>::get().current(),
                      manager::Device<AcceleratorDevice>::get().getPlatformHandle(),
                      MemSpace<AXES1>(size.componentProduct()).toMemoryIndexVec()))
            , view(makePlainView(hostBuffer, size))
        {
            reset(false);
        }

        ~HostStore() override
        {
            eventHub::beginOperation(IJob::TASK_CPU);
        }

        void uploadFrom(DeviceStore<T_Item, T_spaceDim>& other)
        {
            Environment<>::get().Factory().spawnCopyJob(other, *this);
        }

        T_Item* data() override
        {
            eventHub::beginOperation(IJob::TASK_CPU);
            ACCLIB_ASSERT_MSG(this->isPacked(), "Memory must be contiguous!");
            return alpaka::getPtrNative(view);
        }

        void reset(bool keepData = true) override
        {
            eventHub::beginOperation(IJob::TASK_CPU);
            size_t const numElements = this->maxExtentND().componentProduct();
            this->applySize(numElements);
            if(!keepData && numElements != 0)
                memset(reinterpret_cast<void*>(alpaka::getPtrNative(view)), 0, numElements * sizeof(T_Item));
        }

        void setValue(T_Item const& value) override
        {
            auto fillDataBox = this->getAccessor();
            auto liveSize = static_cast<int>(this->size());
            using FlatBoxView = DataAccessorDim1<FieldViewType>;
            FlatBoxView linearBox(fillDataBox, this->maxExtentND());
#pragma omp parallel for
            for(int i = 0; i < liveSize; i++)
            {
                linearBox[i] = value;
            }
        }

        FieldViewType getAccessor() override
        {
            eventHub::beginOperation(IJob::TASK_CPU);
            auto pitchBytes = MemSpace<T_spaceDim>(getPitchesInBytes(view));
            return FieldViewType(PitchedAccessor<T_Item, T_spaceDim>(alpaka::getPtrNative(view), pitchBytes));
        }

        typename Buffer<T_Item, T_spaceDim>::RawSpan getCPtrActiveCount() final
        {
            ACCLIB_ASSERT_MSG(this->isPacked(), "Memory must be contiguous!");
            size_t const size = this->size();
            return {alpaka::getPtrNative(view), size};
        }

        typename Buffer<T_Item, T_spaceDim>::RawSpan getCPtrAllocated() final
        {
            ACCLIB_ASSERT_MSG(this->isPacked(), "Memory must be contiguous!");
            size_t const size = this->maxExtentND().componentProduct();
            eventHub::beginOperation(IJob::TASK_CPU);
            return {alpaka::getPtrNative(view), size};
        }

    private:
        static PtrView makePlainView(BufferType& buffer, MemSpace<T_spaceDim> const& size)
        {
            MemSpace<T_spaceDim> pitchInBytes;
            pitchInBytes.x() = sizeof(T_Item);
            for(uint32_t d = 1u; d < T_spaceDim; ++d)
                pitchInBytes[d] = pitchInBytes[d - 1u] * size[d - 1u];
            return PtrView(
                alpaka::getPtrNative(buffer),
                alpaka::getDev(buffer),
                size.toMemoryIndexVec(),
                pitchInBytes.toMemoryIndexVec());
        }
    };

}
