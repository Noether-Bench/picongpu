
#pragma once

#include "acclib/eventHub/events/DeviceFenceHandle.hpp"
#include "acclib/eventHub/queues/Queue.hpp"
#include "acclib/eventHub/tasks/IJob.hpp"

namespace acclib
{
    class Queue;

    class DeviceJob : public IJob
    {
    public:
        DeviceJob();

        ~DeviceJob() override = default;

        DeviceFenceHandle getFenceHandle() const;

        void setFenceHandle(DeviceFenceHandle const& backendFence);

        bool hasCompleted();

        Queue* computeQueueFor();

        void attachQueue(Queue* newQueue);

        AcceleratorDeviceQueue getBackendQueue();


    protected:
        void activate();


        Queue* stream{nullptr};
        DeviceFenceHandle m_fenceHandle;
        bool hasFenceHandle{false};
        bool completesImmediately{false};
    };

}
