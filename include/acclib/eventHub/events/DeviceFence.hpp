
#pragma once

#include "acclib/backendHelper/acc.hpp"
#include "acclib/assert.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    class DeviceFence
    {
    private:
        AcceleratorDeviceEvent event;
        std::optional<AcceleratorDeviceQueue> stream;
        bool finished{true};

        uint32_t handleCount{0u};


    public:
        DeviceFence();

        ~DeviceFence();

        void acquireHandle();

        void dropHandle();

        AcceleratorDeviceEvent operator*() const
        {
            return event;
        }

        AcceleratorDeviceQueue getRecordQueue() const
        {
            assert(this->stream.has_value());
            return *stream;
        }

        bool hasCompleted();

        void recordFence(AcceleratorDeviceQueue const& stream);
    };
}
