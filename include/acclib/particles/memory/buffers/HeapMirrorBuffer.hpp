
#pragma once

#include "acclib/backendHelper/acc.hpp"
#include "acclib/dataHandling/IManagedData.hpp"
#include "acclib/dimensions/Definition.hpp"

#include <cstdint>
#include <memory>
#include <string>

#if (ALPAKA_ACC_GPU_CUDA_ENABLED || ALPAKA_ACC_GPU_HIP_ENABLED)

#    include <memory>

#    include <mallocMC/mallocMC.hpp>

namespace acclib
{
    template<typename T_MemPool>
    class HeapMirrorBuffer : public IManagedData
    {
    public:
        using DeviceMemoryPool = T_MemPool;
        using BufferType = ::alpaka::Buf<CpuDevice, uint8_t, DimensionTag<AXES1>, BufferIndexType>;

        HeapMirrorBuffer(DeviceMemoryPool& memPool);

        virtual ~HeapMirrorBuffer();

        DatasetKey getSimDataId() override
        {
            return getName();
        }

        static std::string getName()
        {
            return std::string("HeapMirrorBuffer");
        }

        int64_t getOffset()
        {
            return hostBufferShift;
        }

        void synchronize() override;

    private:
        std::optional<BufferType> hostBuffer;
        int64_t hostBufferShift;
        mallocMC::HeapInfo heapRegionInfo;
    };


}

#    include "acclib/particles/memory/buffers/HeapMirrorBuffer_impl.hpp"

#else

namespace acclib
{
    template<typename T_MemPool>
    class HeapMirrorBuffer : public IManagedData
    {
    public:
        HeapMirrorBuffer(T_MemPool const&)
        {
        }

        ~HeapMirrorBuffer() override = default;

        DatasetKey getSimDataId() override
        {
            return getName();
        }

        static std::string getName()
        {
            return std::string("HeapMirrorBuffer");
        }

        int64_t getOffset()
        {
            return 0u;
        }

        void synchronize() override
        {
        }
    };

}
#endif
