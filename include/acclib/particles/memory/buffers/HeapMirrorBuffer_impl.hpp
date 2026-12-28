
#pragma once

#if (ALPAKA_ACC_GPU_CUDA_ENABLED || ALPAKA_ACC_GPU_HIP_ENABLED)

#    include "acclib/backendHelper/Device.hpp"
#    include "acclib/eventHub/eventHub.hpp"
#    include "acclib/math/Vector.hpp"
#    include "acclib/particles/memory/buffers/HeapMirrorBuffer.hpp"
#    include "acclib/types.hpp"

#    include <memory>

namespace acclib
{
    template<typename T_MemPool>
    HeapMirrorBuffer<T_MemPool>::HeapMirrorBuffer(DeviceMemoryPool& memPool)
        :
        heapRegionInfo(memPool.getHeapLocations()[0])
        , hostBufferShift(0)
    {
    }

    template<typename T_MemPool>
    HeapMirrorBuffer<T_MemPool>::~HeapMirrorBuffer()
    {
    }

    template<typename T_MemPool>
    void HeapMirrorBuffer<T_MemPool>::synchronize()
    {
        auto heapByteExtent = acclib::math::Vector<acclib::BufferIndexType, 1>(heapRegionInfo.size).toMemoryIndexVec();

        if(!hostBuffer)
        {
            hostBuffer = alpaka::allocMappedBufIfSupported<uint8_t, BufferIndexType>(
                manager::Device<CpuDevice>::get().current(),
                manager::Device<AcceleratorDevice>::get().getPlatformHandle(),
                heapByteExtent);

            hostBufferShift = static_cast<int64_t>(
                reinterpret_cast<uint8_t*>(heapRegionInfo.p) - alpaka::getPtrNative(*hostBuffer));
        }
        eventHub::beginOperation(IJob::TASK_ACCELERATOR);
        eventHub::beginOperation(IJob::TASK_CPU);

        auto heapPlainView = ::alpaka::ViewPlainPtr<AcceleratorDevice, uint8_t, DimensionTag<AXES1>, acclib::BufferIndexType>(
            (uint8_t*) heapRegionInfo.p,
            manager::Device<AcceleratorDevice>::get().current(),
            heapByteExtent);
        auto alpakaStream = acclib::eventHub::computeQueueFor(IJob::TASK_ACCELERATOR)->getBackendQueue();
        if(heapRegionInfo.size != 0)
            alpaka::memcpy(alpakaStream, *hostBuffer, heapPlainView, heapByteExtent);
        alpaka::wait(alpakaStream);
    }

}

#endif
