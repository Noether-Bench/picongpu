

#pragma once

#include "acclib/assert.hpp"
#include "acclib/eventHub/events/DeviceFence.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    class DeviceFenceHandle
    {
    private:
        DeviceFence* event = nullptr;

    public:
        DeviceFenceHandle() = default;

        DeviceFenceHandle(DeviceFence* const fencePointer);

        DeviceFenceHandle(DeviceFenceHandle const& other);

        DeviceFenceHandle& operator=(DeviceFenceHandle const& other);

        ~DeviceFenceHandle();

        AcceleratorDeviceEvent operator*() const;

        bool hasCompleted();


        AcceleratorDeviceQueue getRecordQueue() const;

        void recordFence(AcceleratorDeviceQueue const& stream);
    };
}
