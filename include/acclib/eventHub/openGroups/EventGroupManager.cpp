

#include "acclib/eventHub/openGroups/EventGroupManager.hpp"

#include "acclib/Environment_iface.hpp"

#include <iostream>

namespace acclib
{
    EventGroupManager::~EventGroupManager()
    {
        if(openGroups.size() == 0)
            std::cerr << "[AccLib] [EventGroupManager] "
                      << "Missing transaction on the stack!" << std::endl;
        else if(openGroups.size() > 1)
            std::cerr << "[AccLib] [EventGroupManager] "
                      << "Unfinished openGroups on the stack" << std::endl;
        openGroups.pop();
    }

    EventGroupManager::EventGroupManager()
    {
        ACCLIB_ASSERT_MSG(
            detail::RuntimeState::sharedInstance().isDeviceChosen(),
            "No device selected you must call Environment< DIM >::bindDevices(...) before this method.");

        openTransaction(JobTicket());
    }

    void EventGroupManager::openTransaction(JobTicket predecessorEvent)
    {
        openGroups.push(EventGroup(predecessorEvent));
    }

    JobTicket EventGroupManager::closeTransaction()
    {
        if(openGroups.size() == 0)
            throw std::runtime_error("Calling closeTransaction on empty transaction stack is not allowed");

        JobTicket event = openGroups.top().currentTransactionEvent();
        openGroups.pop();
        return event;
    }

    void EventGroupManager::beginOperation(IJob::TaskType op)
    {
        if(openGroups.size() == 0)
            throw std::runtime_error("Calling beginOperation on empty transaction stack is not allowed");

        openGroups.top().operation(op);
    }

    Queue* EventGroupManager::computeQueueFor(IJob::TaskType op)
    {
        if(openGroups.size() == 0)
            throw std::runtime_error("Calling beginOperation on empty transaction stack is not allowed");

        return openGroups.top().computeQueueFor(op);
    }

    JobTicket EventGroupManager::assignTransactionEvent(JobTicket const& event)
    {
        if(openGroups.size() == 0)
            throw std::runtime_error("Calling assignTransactionEvent on empty transaction stack is not allowed");

        return openGroups.top().assignTransactionEvent(event);
    }

    JobTicket EventGroupManager::currentTransactionEvent()
    {
        if(openGroups.size() == 0)
            throw std::runtime_error("Calling currentTransactionEvent on empty transaction stack is not allowed");

        return openGroups.top().currentTransactionEvent();
    }

}
