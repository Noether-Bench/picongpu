

#include "acclib/eventHub/tasks/TaskKernel.hpp"

#include "acclib/Environment.hpp"
#include "acclib/eventHub/Manager.hpp"

namespace acclib
{
    void TaskKernel::armChecks()
    {
        checksArmed = true;
        this->activate();

        Manager::sharedInstance().registerTask(this);
        eventHub::assignTransactionEvent(JobTicket(this->getJobId()));
    }
}
