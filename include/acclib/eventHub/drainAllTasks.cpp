

#include "acclib/eventHub/drainAllTasks.hpp"

#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/openGroups/EventGroupManager.hpp"

namespace acclib::eventHub
{
    void drainAllTasks()
    {
        Manager::sharedInstance().drainAllTasks();
    }
}
