

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/plugins/IMappedPlugin.hpp"
#include "plasmasim/plugins/PluginCatalog.hpp"
#include "plasmasim/plugins/multi/IVariantFactory.hpp"
#include "plasmasim/plugins/output/IOutputBackend.hpp"

#if (ENABLE_PARTICLE_MESH_DATA == 1)
#    include "plasmasim/plugins/openPMD/fileOutputBackend.hpp"
#endif
#include <acclib/moduleSystem/ModuleConnector.hpp>

#include <map>
#include <memory>
#include <stdexcept>
#include <string>

namespace plasmasim
{
    class RestartWriter : public IMappedPlugin
    {
    public:
        RestartWriter() : snapshotFilename("checkpoint")
        {
#if (ENABLE_PARTICLE_MESH_DATA == 1)
            storageBackendsHelp["openPMD"] = std::shared_ptr<plugins::multi::IVariantFactory>(openPMD::makeWriterHelp());
#endif
            if(!storageBackendsHelp.empty())
            {
                snapshotBackendName = storageBackendsHelp.begin()->first;
                restoreBackendName = storageBackendsHelp.begin()->first;
            }

            uint32_t numBackendsSeen = 0u;
            for(auto& backend : storageBackendsHelp)
            {
                if(numBackendsSeen >= 1u)
                    backendNameList += ", ";
                backendNameList += backend.first;
                ++numBackendsSeen;
            }

            Environment<>::get().ModuleConnector().registerModule(this);
        }

        ~RestartWriter() override = default;

        void pluginDeclareOptions(boost::program_options::options_description& desc) override
        {
            namespace po = boost::program_options;
            if(storageBackendsHelp.empty())
                desc.add_options()("checkpoint", "plugin disabled [compiled without dependency openPMD-api]");
            else
                desc.add_options()(
                    "checkpoint.backend",
                    po::value<std::string>(&snapshotBackendName),
                    (std::string("Optional backend for checkpointer [") + backendNameList
                     + "] default: " + snapshotBackendName)
                        .c_str())(
                    "checkpoint.file",
                    po::value<std::string>(&snapshotFilename),
                    "Optional checkpoint filename (prefix)")(
                    "checkpoint.restart.backend",
                    po::value<std::string>(&restoreBackendName),
                    (std::string("Optional backend for restarting [") + backendNameList
                     + "] default: " + restoreBackendName)
                        .c_str())(
                    "checkpoint.restart.file",
                    po::value<std::string>(&restoreFilename),
                    "checkpoint restart filename (prefix)")(
                    "checkpoint.restart.chunkSize",
                    po::value<uint32_t>(&restoreChunkSize)->default_value(1'000'000u),
                    "Number of particles processed in one kernel call during restart to prevent frame count blowup");

            for(auto& backend : storageBackendsHelp)
                backend.second->expandOptions(desc, "checkpoint.");
        }

        std::string pluginDisplayName() const override
        {
            return "RestartWriter";
        }

        void notify(uint32_t) override
        {
        }

        void setTilingDescription(TilingDesc* cellSetup) override
        {
            m_cellLayout = cellSetup;
        }

        void checkpoint(uint32_t currentStep, std::string const checkpointFolder) override
        {
            auto selectedBackendIt = storageBackends.find(snapshotBackendName);
            if(selectedBackendIt != storageBackends.end())
            {
                selectedBackendIt->second->saveCheckpoint(currentStep, checkpointFolder, snapshotFilename);
            }
        }

        void restart(uint32_t restartIteration, std::string const resumeFolder) override
        {
            auto restoreBackendIt = storageBackends.find(restoreBackendName);
            if(restoreBackendIt != storageBackends.end())
            {
                restoreBackendIt->second->restoreSimState(restartIteration, resumeFolder, restoreFilename, restoreChunkSize);
            }
        }

        void onSimulationBegin() override
        {
            if(snapshotBackendInitialized)
            {
                return;
            }

            auto const& runConfig = Environment<>::get().RunDescription();

            if(!runConfig.isCheckpointEnabled())
            {
                return;
            }

            auto selectedBackendIt = storageBackends.find(snapshotBackendName);
            if(selectedBackendIt == storageBackends.end())
            {
                return;
            }

            selectedBackendIt->second->setupInstance(
                plugins::multi::IVariant::CheckpointVariant{
                    snapshotFilename,
                    runConfig.getCheckpointPath()});
            snapshotBackendInitialized = true;
        }

    private:
        void pluginSetup() override
        {
            for(auto& storageHelpEntry : storageBackendsHelp)
            {
                if(storageHelpEntry.second->countInstances() > 0u)
                    storageHelpEntry.second->checkOptionValues();

                size_t const numPluginInstances = storageHelpEntry.second->countInstances();
                if(numPluginInstances > 1u)
                    throw std::runtime_error(
                        pluginDisplayName() + ": is no a multi plugin, each option can only be selected once.");
            }

            if(restoreFilename.empty())
            {
                restoreFilename = snapshotFilename;
            }

            if(storageBackendsHelp.empty())
                return;

            auto selectedBackendHelpIt = storageBackendsHelp.find(snapshotBackendName);
            if(selectedBackendHelpIt == storageBackendsHelp.end())
                throw std::runtime_error(
                    std::string("IO-backend ") + snapshotBackendName
                    + " for savedSteps not found, possible backends: " + backendNameList);

            storageBackends[snapshotBackendName] = std::static_pointer_cast<IOutputBackend>(
                selectedBackendHelpIt->second->create(selectedBackendHelpIt->second, 0, m_cellLayout));
        }

        void pluginRelease() override
        {
            storageBackends.clear();
        }

        std::string backendNameList;

        std::string snapshotBackendName;
        std::string snapshotFilename;

        std::string restoreBackendName;
        std::string restoreFilename;
        uint32_t restoreChunkSize{0u};

        std::map<std::string, std::shared_ptr<IOutputBackend>> storageBackends;

        std::map<std::string, std::shared_ptr<plugins::multi::IVariantFactory>> storageBackendsHelp;

        bool snapshotBackendInitialized{false};

        TilingDesc* m_cellLayout = nullptr;
    };

}

CODE_REGISTER_PLUGIN(plasmasim::RestartWriter);
