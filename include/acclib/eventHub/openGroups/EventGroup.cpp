
#include "acclib/eventHub/openGroups/EventGroup.hpp"

#include "acclib/Environment.hpp"
#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/events/JobTicket.hpp"
#include "acclib/eventHub/queues/QueueRing.hpp"
#include "acclib/eventHub/tasks/DeviceJob.hpp"

namespace acclib
{
    EventGroup::EventGroup(JobTicket event) : accumulatedEvent(event)
    {
    }

    JobTicket EventGroup::assignTransactionEvent(JobTicket const& event)
    {
        accumulatedEvent += event;
        return accumulatedEvent;
    }

    JobTicket EventGroup::currentTransactionEvent()
    {
        return accumulatedEvent;
    }

    void EventGroup::operation(IJob::TaskType operation)
    {
        if(operation == IJob::TASK_ACCELERATOR)
        {
            Manager& manager = Manager::sharedInstance();

            IJob* unfinishedTask = manager.lookupTask(this->accumulatedEvent.getTargetId());
            if(unfinishedTask != nullptr && unfinishedTask->getJobKind() == IJob::TASK_ACCELERATOR)
                return;
        }
        accumulatedEvent.awaitTaskDone();
    }

    Queue* EventGroup::computeQueueFor(IJob::TaskType)
    {
        Manager& manager = Manager::sharedInstance();
        IJob* unfinishedTask = manager.lookupTask(this->accumulatedEvent.getTargetId());

        if(unfinishedTask != nullptr)
        {
            if(unfinishedTask->getJobKind() == IJob::TASK_ACCELERATOR)
            {
                auto* task = static_cast<DeviceJob*>(unfinishedTask);
                return task->computeQueueFor();
            }
            accumulatedEvent.awaitTaskDone();
        }
        return Environment<>::get().QueueRing().getNextQueue();
    }

}
