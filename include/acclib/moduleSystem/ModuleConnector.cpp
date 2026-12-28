
#include "acclib/moduleSystem/ModuleConnector.hpp"

#include "acclib/moduleSystem/ITriggerable.hpp"
#include "acclib/moduleSystem/IModule.hpp"
#include "acclib/moduleSystem/Slice.hpp"
#include "acclib/moduleSystem/isStepScheduled.hpp"
#include "acclib/moduleSystem/parseSlice.hpp"

#include <list>
#include <string>
#include <vector>

namespace acclib
{
    void ModuleConnector::registerModule(IModule* plugin)
    {
        if(plugin != nullptr)
        {
            plugins.push_back(plugin);
        }
        else
            throw ModuleException("Registering nullptr as a plugin is not allowed.");
    }

    void ModuleConnector::attachModules()
    {
        for(auto iter = plugins.begin(); iter != plugins.end(); ++iter)
        {
            if(!(*iter)->isAttached())
            {
                (*iter)->load();
            }
        }
    }

    void ModuleConnector::detachModules()
    {
        for(auto iter = plugins.rbegin(); iter != plugins.rend(); ++iter)
        {
            if((*iter)->isAttached())
            {
                (*iter)->markUnloaded();
            }
        }
        plugins.clear();
    }

    std::list<po::options_description> ModuleConnector::declareOptions()
    {
        std::list<po::options_description> option_descriptions;

        for(auto iter = plugins.begin(); iter != plugins.end(); ++iter)
        {
            po::options_description desc((*iter)->pluginDisplayName());
            (*iter)->pluginDeclareOptions(desc);
            option_descriptions.push_back(desc);
        }

        return option_descriptions;
    }

    void ModuleConnector::setTriggerPeriod(ITriggerable* triggeredObj, std::string const& period)
    {
        if(triggeredObj != nullptr)
        {
            if(!period.empty())
            {
                TimeSliceSeq timeSliceList = moduleSystem::stringToTimeSlices(period);
                triggerList.push_back(std::make_pair(triggeredObj, timeSliceList));
            }
        }
        else
            throw ModuleException("Notifications for a nullptr object are not allowed.");
    }

    void ModuleConnector::triggerModules(uint32_t currentStep)
    {
        for(auto iter = triggerList.begin(); iter != triggerList.end(); ++iter)
        {
            if(isStepScheduled((*iter).second, currentStep))
            {
                ITriggerable* triggeredObj = iter->first;
                triggeredObj->notify(currentStep);
                triggeredObj->setLastTriggerStep(currentStep);
            }
        }
    }

    void ModuleConnector::saveModules(uint32_t currentStep, std::string const checkpointFolder)
    {
        for(auto iter = plugins.begin(); iter != plugins.end(); ++iter)
        {
            (*iter)->checkpoint(currentStep, checkpointFolder);
            (*iter)->setLastSaveStep(currentStep);
        }
    }

    void ModuleConnector::restartModules(uint32_t restartIteration, std::string const resumeFolder)
    {
        for(auto iter = plugins.begin(); iter != plugins.end(); ++iter)
        {
            (*iter)->restart(restartIteration, resumeFolder);
        }
    }

    void ModuleConnector::simulationStartModules()
    {
        for(auto iter = plugins.begin(); iter != plugins.end(); ++iter)
        {
            (*iter)->onSimulationBegin();
        }
    }

    std::list<IModule*> ModuleConnector::getAllModules() const
    {
        return this->plugins;
    }

}
