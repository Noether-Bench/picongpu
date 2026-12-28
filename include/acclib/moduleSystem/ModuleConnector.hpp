
#pragma once

#include "acclib/Environment_iface.hpp"
#include "acclib/moduleSystem/ITriggerable.hpp"
#include "acclib/moduleSystem/IModule.hpp"
#include "acclib/moduleSystem/Slice.hpp"

#include <list>
#include <string>
#include <vector>

namespace acclib
{
    namespace po = boost::program_options;

    class ModuleConnector
    {
    private:
        using TimeSliceSeq = std::vector<moduleSystem::Slice>;
        using ModulePair = std::pair<ITriggerable*, TimeSliceSeq>;
        using TriggerList = std::list<ModulePair>;

    public:
        void registerModule(IModule* plugin);

        void attachModules();

        void detachModules();

        std::list<po::options_description> declareOptions();

        void setTriggerPeriod(ITriggerable* triggeredObj, std::string const& period);

        void triggerModules(uint32_t currentStep);

        void saveModules(uint32_t currentStep, std::string const checkpointFolder);

        void restartModules(uint32_t restartIteration, std::string const resumeFolder);

        void simulationStartModules();

        template<typename ExtensionType>
        std::vector<ExtensionType*> getModulesFromType()
        {
            {
                std::vector<ExtensionType*> result;
                for(auto iter = plugins.begin(); iter != plugins.end(); iter++)
                {
                    auto* plugin = dynamic_cast<ExtensionType*>(*iter);
                    if(plugin != nullptr)
                        result.push_back(plugin);
                }
                return result;
            }
        }

        std::list<IModule*> getAllModules() const;

    private:
        friend struct detail::Environment;

        static ModuleConnector& sharedInstance()
        {
            static ModuleConnector instance;
            return instance;
        }

        ModuleConnector() = default;

        virtual ~ModuleConnector() = default;

        std::list<IModule*> plugins;
        TriggerList triggerList;
    };
}
