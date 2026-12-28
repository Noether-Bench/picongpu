
#pragma once

#include "plasmasim/CliOptionParser.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/initialization/StartupController.hpp"
#include "plasmasim/plugins/PluginHub.hpp"
#include "plasmasim/simulation/control/Simulation.hpp"

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/dimensions/ExtentLayout.hpp>
#include <acclib/mappings/kernel/TilingDescription.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/moduleSystem/ModuleConnector.hpp>

#include <boost/program_options/options_description.hpp>

#include <iostream>

namespace plasmasim
{
    using namespace acclib;

    class RunLauncher : public IModule
    {
    private:
        using OptionGroupList = std::list<boost::program_options::options_description>;
        Simulation simulationInstance{};
        StartupController initialiserObject{};
        PluginHub pluginRegistry{};

        TilingDesc* tilingDesc{nullptr};

    public:
        RunLauncher()
        {
            simulationInstance.attachInitDriver(initialiserObject);
        }

        std::string pluginDisplayName() const override
        {
            return "PlasmaSim simulation starter";
        }

        void start()
        {
            ModuleConnector& pluginHub = Environment<>::get().ModuleConnector();
            pluginHub.attachModules();
            log<codeLog::RUN_STATE>("Startup");
            simulationInstance.launchRun();
        }

        void pluginDeclareOptions(po::options_description&) override
        {
        }

        void notify(uint32_t) override
        {
        }

        CliOptionParser::Status parseArguments(int argc, char** argv)
        {
            CliOptionParser& ap = CliOptionParser::sharedInstance();
            ModuleConnector& pluginHub = Environment<>::get().ModuleConnector();

            po::options_description simOptionGroup(simulationInstance.pluginDisplayName());
            simulationInstance.pluginDeclareOptions(simOptionGroup);
            ap.registerOptions(simOptionGroup);

            po::options_description initOptionGroup(initialiserObject.pluginDisplayName());
            initialiserObject.pluginDeclareOptions(initOptionGroup);
            ap.registerOptions(initOptionGroup);

            po::options_description pluginOptionGroup(pluginRegistry.pluginDisplayName());
            pluginRegistry.pluginDeclareOptions(pluginOptionGroup);
            ap.registerOptions(pluginOptionGroup);

            OptionGroupList options = pluginHub.declareOptions();

            for(OptionGroupList::const_iterator iter = options.begin(); iter != options.end(); ++iter)
            {
                ap.registerOptions(*iter);
            }

            return ap.parse(argc, argv);
        }

        void restart(uint32_t, std::string const) override
        {
        }

        void checkpoint(uint32_t, std::string const) override
        {
        }


    protected:
        void pluginSetup() override
        {
            simulationInstance.load();
            tilingDesc = simulationInstance.getTilingDescription();
            pluginRegistry.setTilingDescription(tilingDesc);
            initialiserObject.setTilingDescription(tilingDesc);
        }

        void pluginRelease() override
        {
            ModuleConnector& pluginHub = Environment<>::get().ModuleConnector();
            pluginHub.detachModules();
            initialiserObject.markUnloaded();
            pluginRegistry.markUnloaded();
            simulationInstance.markUnloaded();
        }

    private:
        void echoLaunchArgs(int argc, char** argv)
        {
            std::cout << "Start Parameters: ";
            for(int i = 0; i < argc; ++i)
            {
                std::cout << argv[i] << " ";
            }
            std::cout << std::endl;
        }
    };
}
