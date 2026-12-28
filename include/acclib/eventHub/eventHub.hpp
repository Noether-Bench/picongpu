
#pragma once

#include "acclib/eventHub/events/JobTicket.hpp"
#include "acclib/eventHub/mpiSync.hpp"
#include "acclib/eventHub/queues/Queue.hpp"
#include "acclib/eventHub/tasks/IJob.hpp"
#include "acclib/eventHub/drainAllTasks.hpp"

namespace acclib::eventHub
{
    void openTransaction(JobTicket predecessorEvent = JobTicket());

    JobTicket closeTransaction();

    void beginOperation(IJob::TaskType op);

    JobTicket assignTransactionEvent(JobTicket const& event);

    JobTicket currentTransactionEvent();

    Queue* computeQueueFor(IJob::TaskType op);
}
