

#pragma once

#include "acclib/Environment_iface.hpp"
#include "acclib/debug/AccLibVerbose.hpp"
#include "acclib/eventHub/events/DeviceFence.hpp"
#include "acclib/eventHub/events/DeviceFenceHandle.hpp"
#include "acclib/types.hpp"

#include <list>
#include <memory>
#include <vector>

namespace acclib
{
    class FencePool
    {
    public:
        DeviceFenceHandle pop()
        {
            if(idleFences.size() != 0)
            {
                DeviceFenceHandle result = idleFences.front();
                idleFences.pop_front();
                return result;
            }
            createFences();
            return pop();
        }

        void push(DeviceFence* const ev)
        {
            if(!isShutDown)
                idleFences.push_back(DeviceFenceHandle(ev));
        }

        void createFences(size_t count = 1u)
        {
            for(size_t i = 0u; i < count; i++)
            {
                events.push_back(std::make_unique<DeviceFence>());
                push(events.back().get());
            }
        }

        size_t getFenceCount()
        {
            return events.size();
        }

    private:
        friend struct detail::Environment;

        static FencePool& sharedInstance()
        {
            static FencePool instance;
            return instance;
        }

        FencePool() = default;

        ~FencePool()
        {
            log(libLog::DEVICE_RUNTIME() + libLog::EVENT(), "shutdown FencePool with %1% events") % getFenceCount();
            isShutDown = true;
            idleFences.clear();
            events.clear();
        }

        std::vector<std::unique_ptr<DeviceFence>> events;

        std::list<DeviceFenceHandle> idleFences;

        bool isShutDown{false};
    };
}
