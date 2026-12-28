
#pragma once

#include "acclib/eventHub/events/DeviceFenceHandle.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    class Queue
    {
    public:
        Queue();

        virtual ~Queue();

        AcceleratorDeviceQueue getBackendQueue() const;

        void awaitFence(DeviceFenceHandle const& ev);

    private:
        AcceleratorDeviceQueue queue;
    };

}
