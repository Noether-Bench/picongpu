
#include "acclib/eventHub/events/JobTicket.hpp"

#include "acclib/Environment.hpp"
#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/tasks/IJob.hpp"
#include "acclib/eventHub/tasks/JoinJob.hpp"

namespace acclib
{
    JobTicket::JobTicket(id_t taskKey) : taskKey(taskKey)
    {
    }

    std::string JobTicket::toString()
    {
        IJob* task = Manager::sharedInstance().lookupTask(taskKey);
        if(task != nullptr)
            return task->toString();

        return std::string();
    }

    bool JobTicket::hasCompleted()
    {
        return (Manager::sharedInstance().lookupTask(taskKey) == nullptr);
    }

    id_t JobTicket::getTargetId() const
    {
        return taskKey;
    }

    void JobTicket::awaitTaskDone() const
    {
        Manager::sharedInstance().awaitTaskDone(taskKey);
    }

    JobTicket JobTicket::operator+(JobTicket const& other)
    {
        JobTicket tmp = *this;
        return tmp += other;
    }

    JobTicket& JobTicket::operator+=(JobTicket const& other)
    {
        Manager& manager = Manager::sharedInstance();

        if(this->taskKey == other.taskKey)
            return *this;

        IJob* lhsJob = manager.lookupTask(this->taskKey);
        if(lhsJob == nullptr)
        {
            this->taskKey = other.taskKey;
            return *this;
        }

        IJob* rhsJob = manager.lookupTask(other.taskKey);
        if(rhsJob == nullptr)
        {
            return *this;
        }

        auto* joinedJob = new JoinJob(*lhsJob, *rhsJob);
        this->taskKey = joinedJob->getJobId();
        manager.registerPassiveTask(joinedJob);

        return *this;
    }

}
