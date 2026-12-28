

#include "acclib/eventHub/tasks/DeviceJob.hpp"

#include "acclib/Environment.hpp"
#include "acclib/assert.hpp"

namespace acclib
{
    DeviceJob::DeviceJob() : IJob()
    {
        this->setJobKind(IJob::TASK_ACCELERATOR);
    }

    DeviceFenceHandle DeviceJob::getFenceHandle() const
    {
        ACCLIB_ASSERT(hasFenceHandle);
        return m_fenceHandle;
    }

    void DeviceJob::setFenceHandle(DeviceFenceHandle const& backendFence)
    {
        this->hasFenceHandle = true;
        this->m_fenceHandle = backendFence;
    }

    bool DeviceJob::hasCompleted()
    {
        if(completesImmediately)
            return true;
        if(hasFenceHandle)
        {
            if(m_fenceHandle.hasCompleted())
            {
                completesImmediately = true;
                return true;
            }
        }
        return false;
    }

    Queue* DeviceJob::computeQueueFor()
    {
        if(stream == nullptr)
            stream = eventHub::computeQueueFor(TASK_ACCELERATOR);
        return stream;
    }

    void DeviceJob::attachQueue(Queue* newQueue)
    {
        ACCLIB_ASSERT(newQueue != nullptr);
        ACCLIB_ASSERT(stream == nullptr);
        this->stream = newQueue;
    }

    AcceleratorDeviceQueue DeviceJob::getBackendQueue()
    {
        if(stream == nullptr)
            stream = eventHub::computeQueueFor(TASK_ACCELERATOR);
        return stream->getBackendQueue();
    }

    void DeviceJob::activate()
    {
        m_fenceHandle = Environment<>::get().FencePool().pop();
        m_fenceHandle.recordFence(getBackendQueue());
        hasFenceHandle = true;
    }

}
