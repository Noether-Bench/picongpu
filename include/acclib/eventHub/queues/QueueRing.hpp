

#pragma once

#include "acclib/Environment_iface.hpp"
#include "acclib/backendHelper/Device.hpp"
#include "acclib/backendHelper/acc.hpp"
#include "acclib/eventHub/queues/Queue.hpp"
#include "acclib/types.hpp"

#include <stdexcept>
#include <string>
#include <vector>

namespace acclib
{
    class QueueRing
    {
    public:
        Queue* getNextQueue()
        {
            if(!queuesReady)
                throw std::runtime_error(
                    std::string("QueueRing is not activated but getNextQueue() was called"));
            size_t previousIndex = nextQueueIndex;
            nextQueueIndex++;
            if(nextQueueIndex == queues.size())
                nextQueueIndex = 0;

            return queues[previousIndex].get();
        }

        virtual ~QueueRing()
        {
            queues.clear();

            alpaka::wait(manager::Device<AcceleratorDevice>::get().current());
            manager::Device<AcceleratorDevice>::get().reset();
        }

        void appendQueues(size_t count)
        {
            for(size_t i = 0; i < count; i++)
            {
                queues.push_back(std::make_shared<Queue>());
            }
        }

        void activate()
        {
            appendQueues(1);
            queuesReady = true;
        }

        size_t getQueueCount()
        {
            return queues.size();
        }

    private:
        friend struct detail::Environment;

        QueueRing() = default;

        static QueueRing& sharedInstance()
        {
            static QueueRing instance;
            return instance;
        }

        std::vector<std::shared_ptr<Queue>> queues;
        size_t nextQueueIndex{0};
        bool queuesReady{false};
    };

}
