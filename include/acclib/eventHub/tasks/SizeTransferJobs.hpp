
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/eventHub/events/kernelEventHooks.hpp"
#include "acclib/eventHub/tasks/DeviceJob.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    struct KernelWriteWord
    {
        template<typename T_Executor>
        DEVICE_INLINE void operator()(T_Executor const&, size_t* pointer, size_t const size) const
        {
            *pointer = size;
        }
    };

    template<typename T_DeviceStore>
    class WriteSizeJob : public DeviceJob
    {
    public:
        WriteSizeJob(T_DeviceStore& dst, size_t size) : DeviceJob(), destination(&dst), size(size)
        {
        }

        ~WriteSizeJob() override
        {
            notify(this->jobId, STORE_VALUE, nullptr);
        }

        void init() override
        {
            applySize();
        }

        bool runStep() override
        {
            return hasCompleted();
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            return "WriteSizeJob";
        }

    private:
        void applySize()
        {
            auto deviceSizeBuf = destination->activeCountOnDevice();

            auto unitExtent = NdVector<AXES1>(1).toKernelIndexVec();
            auto singleWorkDiv
                = alpaka::WorkDivMembers<DimensionTag<AXES1>, IdxType>{unitExtent, unitExtent, unitExtent};
            auto writeWordKernel = alpaka::createTaskKernel<Acc<AXES1>>(
                singleWorkDiv,
                KernelWriteWord{},
                alpaka::getPtrNative(deviceSizeBuf),
                size);
            auto queue = this->getBackendQueue();
            alpaka::enqueue(queue, writeWordKernel);

            activate();
        }

        T_DeviceStore* destination;
        size_t const size;
    };

    template<typename T_DeviceStore>
    class ReadSizeJob : public DeviceJob
    {
    public:
        ReadSizeJob(T_DeviceStore& deviceSizeBuffer) : DeviceJob(), buffer(&deviceSizeBuffer)
        {
        }

        ~ReadSizeJob() override
        {
            notify(this->jobId, FETCH_VALUE, nullptr);
        }

        bool runStep() override
        {
            return hasCompleted();
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        void init() override
        {
            auto queue = this->getBackendQueue();
            alpaka::memcpy(
                queue,
                buffer->hostActiveCount(),
                buffer->deviceActiveCount(),
                MemSpace<AXES1>(1).toMemoryIndexVec());
            this->activate();
        }

        std::string toString() override
        {
            return "ReadSizeJob";
        }

    private:
        T_DeviceStore* buffer;
    };

}
