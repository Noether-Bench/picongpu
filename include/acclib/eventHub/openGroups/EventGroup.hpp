
#pragma once

#include "acclib/eventHub/events/JobTicket.hpp"
#include "acclib/eventHub/tasks/IJob.hpp"

namespace acclib
{
    class Queue;

    class EventGroup
    {
    public:
        EventGroup(JobTicket event);

        JobTicket assignTransactionEvent(JobTicket const& event);

        JobTicket currentTransactionEvent();

        void operation(IJob::TaskType operation);

        Queue* computeQueueFor(IJob::TaskType operation);

    private:
        JobTicket accumulatedEvent;
    };

}
