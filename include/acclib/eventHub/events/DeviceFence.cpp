

#include "acclib/eventHub/events/DeviceFence.hpp"

#include "acclib/Environment.hpp"
#include "acclib/backendHelper/Device.hpp"
#include "acclib/backendHelper/acc.hpp"
#include "acclib/eventHub/events/DeviceFenceHandle.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    DeviceFence::DeviceFence() : event(AcceleratorDeviceEvent(manager::Device<AcceleratorDevice>::get().current()))
    {
        log(libLog::DEVICE_RUNTIME() + libLog::EVENT(), "create event");
    }

    DeviceFence::~DeviceFence()
    {
        ACCLIB_ASSERT(handleCount == 0u);
        log(libLog::DEVICE_RUNTIME() + libLog::EVENT(), "sync and delete event");
        alpaka::wait(event);
    }

    void DeviceFence::acquireHandle()
    {
        ++handleCount;
    }

    void DeviceFence::dropHandle()
    {
        assert(handleCount != 0u);
        uint32_t previousCount = handleCount--;
        if(previousCount == 1u)
        {
            stream.reset();
            finished = true;

            Environment<>::get().FencePool().push(this);
        }
    }

    bool DeviceFence::hasCompleted()
    {
        if(!finished)
        {
            assert(stream.has_value());
            finished = alpaka::isComplete(event);
        }
        return finished;
    }

    void DeviceFence::recordFence(AcceleratorDeviceQueue const& stream)
    {
        assert(!this->stream.has_value());
        finished = false;
        this->stream = stream;
        alpaka::enqueue(*this->stream, event);
    }

}
