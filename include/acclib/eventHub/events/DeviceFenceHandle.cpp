
#include "acclib/eventHub/events/DeviceFenceHandle.hpp"

#include "acclib/backendHelper/acc.hpp"

namespace acclib
{
    DeviceFenceHandle::DeviceFenceHandle(DeviceFence* const fencePointer) : event(fencePointer)
    {
        event->acquireHandle();
    }

    DeviceFenceHandle::DeviceFenceHandle(DeviceFenceHandle const& other)
    {
        *this = other;
    }

    DeviceFenceHandle& DeviceFenceHandle::operator=(DeviceFenceHandle const& other)
    {
        if(event)
            event->dropHandle();
        event = other.event;
        if(event)
            event->acquireHandle();
        return *this;
    }

    DeviceFenceHandle::~DeviceFenceHandle()
    {
        if(event)
            event->dropHandle();
        event = nullptr;
    }

    AcceleratorDeviceEvent DeviceFenceHandle::operator*() const
    {
        assert(event);
        return **event;
    }

    bool DeviceFenceHandle::hasCompleted()
    {
        ACCLIB_ASSERT(event);
        return event->hasCompleted();
    }

    AcceleratorDeviceQueue DeviceFenceHandle::getRecordQueue() const
    {
        ACCLIB_ASSERT(event);
        return event->getRecordQueue();
    }

    void DeviceFenceHandle::recordFence(AcceleratorDeviceQueue const& stream)
    {
        ACCLIB_ASSERT(event);
        event->recordFence(stream);
    }

}
