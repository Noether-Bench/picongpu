
#pragma once

#include "acclib/eventHub/events/JobTicket.hpp"
#include "acclib/eventHub/openGroups/EventGroup.hpp"

#include <stack>

namespace acclib
{
    class EventGroupManager
    {
    public:
        virtual ~EventGroupManager()  ;

        void openTransaction(JobTicket predecessorEvent = JobTicket());

        JobTicket closeTransaction();

        void beginOperation(IJob::TaskType op);

        JobTicket assignTransactionEvent(JobTicket const& event);

        JobTicket currentTransactionEvent();

        Queue* computeQueueFor(IJob::TaskType op);

        static EventGroupManager& sharedInstance()
        {
            static EventGroupManager instance;
            return instance;
        }

        EventGroupManager(EventGroupManager const& cc) = delete;

    private:
        EventGroupManager();

        std::stack<EventGroup> openGroups;
    };


}
