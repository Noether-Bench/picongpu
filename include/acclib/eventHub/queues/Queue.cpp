
#include "acclib/eventHub/queues/Queue.hpp"

#include "acclib/backendHelper/Device.hpp"
#include "acclib/backendHelper/acc.hpp"

#include <alpaka/alpaka.hpp>

namespace acclib
{
    Queue::Queue() : queue(AcceleratorDeviceQueue(manager::Device<AcceleratorDevice>::get().current()))
    {
    }

    Queue::~Queue()
    {
        alpaka::wait(queue);
    }

    AcceleratorDeviceQueue Queue::getBackendQueue() const
    {
        return queue;
    }

    void Queue::awaitFence(DeviceFenceHandle const& ev)
    {
        if(queue != ev.getRecordQueue())
        {
            auto backendFence = *ev;
            auto queue = this->getBackendQueue();
            alpaka::wait(queue, backendFence);
        }
    }
}
