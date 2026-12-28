

#include "acclib/eventHub/eventHub.hpp"

#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/openGroups/EventGroupManager.hpp"

namespace acclib::eventHub
{
    void openTransaction(JobTicket predecessorEvent)
    {
        EventGroupManager::sharedInstance().openTransaction(predecessorEvent);
    }

    JobTicket closeTransaction()
    {
        return EventGroupManager::sharedInstance().closeTransaction();
    }

    void beginOperation(IJob::TaskType op)
    {
        EventGroupManager::sharedInstance().beginOperation(op);
    };

    JobTicket assignTransactionEvent(JobTicket const& event)
    {
        return EventGroupManager::sharedInstance().assignTransactionEvent(event);
    }

    JobTicket currentTransactionEvent()
    {
        return EventGroupManager::sharedInstance().currentTransactionEvent();
    }

    Queue* computeQueueFor(IJob::TaskType op)
    {
        return EventGroupManager::sharedInstance().computeQueueFor(op);
    }
}
