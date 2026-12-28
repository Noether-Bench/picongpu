

#include "common/textCheckpointIO.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/plugins/IMappedPlugin.hpp"
#include "plasmasim/plugins/PluginCatalog.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/Reduce.hpp>
#include <acclib/particles/operations/ParticleTally.hpp>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

namespace plasmasim
{
    using namespace acclib;

    template<class SpeciesStorageType>
    class ParticleTally : public IMappedPlugin
    {
    private:
        TilingDesc* cellSetup{nullptr};
        std::string triggerInterval;

        std::string pluginName;
        std::string outputPrefix;
        std::string filename;

        std::ofstream dumpFile;
        bool emitOnThisRank{false};

        mpi::MPISubgroupReducer reduce;

    public:
        ParticleTally()
            : pluginName("ParticleTally: count macro particles of a species")
            , outputPrefix(SpeciesStorageType::PageType::getName() + std::string("_macroParticlesCount"))
            , filename(outputPrefix + ".dat")

        {
            Environment<>::get().ModuleConnector().registerModule(this);
        }

        ~ParticleTally() override = default;

        void notify(uint32_t currentStep) override
        {
            tallyParticles<INNER + OUTER>(currentStep);
        }

        void pluginDeclareOptions(po::options_description& desc) override
        {
            desc.add_options()(
                (outputPrefix + ".period").c_str(),
                po::value<std::string>(&triggerInterval),
                "enable plugin [for each n-th step]");
        }

        std::string pluginDisplayName() const override
        {
            return pluginName;
        }

        void setTilingDescription(TilingDesc* cellSetup) override
        {
            this->cellSetup = cellSetup;
        }

    private:
        void pluginSetup() override
        {
            if(!triggerInterval.empty())
            {
                emitOnThisRank = reduce.isResultReady(mpi::reductionStrategies::Reduce());

                if(emitOnThisRank)
                {
                    dumpFile.open(filename.c_str(), std::ofstream::out | std::ostream::trunc);
                    if(!dumpFile)
                    {
                        std::cerr << "Can't open file [" << filename << "] for output, disable plugin output. "
                                  << std::endl;
                        emitOnThisRank = false;
                    }
                    dumpFile << "#step count"
                            << " \n";
                }

                Environment<>::get().ModuleConnector().setTriggerPeriod(this, triggerInterval);
            }
        }

        void pluginRelease() override
        {
            if(!triggerInterval.empty())
            {
                if(emitOnThisRank)
                {
                    dumpFile.flush();
                    dumpFile << std::endl;
                    if(dumpFile.fail())
                        std::cerr << "Error on flushing file [" << filename << "]. " << std::endl;
                    dumpFile.close();
                }
            }
        }

        void restart(uint32_t restartIteration, std::string const resumeFolder) override
        {
            if(!emitOnThisRank)
                return;

            emitOnThisRank = loadTextCheckpoint(filename, restartIteration, resumeFolder, dumpFile);
        }

        void checkpoint(uint32_t currentStep, std::string const checkpointFolder) override
        {
            if(!emitOnThisRank)
                return;

            saveTextCheckpoint(filename, currentStep, checkpointFolder, dumpFile);
        }

        template<uint32_t REGION>
        void tallyParticles(uint32_t currentStep)
        {
            unsigned64_cu size;

            GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
            NdVector<spatialDims> const partitionExtent(gridPartition.getLocalRegion().size);

            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            auto particles = dc.get<SpeciesStorageType>(SpeciesStorageType::PageType::getName());

            auto globalIdSource = dc.get<IdAllocator>("nextJobId");
            particles::filter::OneInputInterface<particles::filter::All> ptclFilter{currentStep, globalIdSource->getDeviceCounter()};

            size = acclib::particleTally::tallyOnDevice<REGION>(
                *particles,
                *cellSetup,
                NdVector<spatialDims>(),
                partitionExtent,
                ptclFilter);

            unsigned64_cu maxCountPerDevice;
            if(codeLog::active_levels & codeLog::SEVERE::lvl)
            {
                reduce(acclib::math::operation::Max(), &maxCountPerDevice, &size, 1, mpi::reductionStrategies::Reduce());
            }


            unsigned64_cu summedCount;
            reduce(acclib::math::operation::Add(), &summedCount, &size, 1, mpi::reductionStrategies::Reduce());

            if(emitOnThisRank)
            {
                if(codeLog::active_levels & codeLog::SEVERE::lvl)
                {
                    log<codeLog::SEVERE>("maximum number of  particles on a GPU : %d\n") % maxCountPerDevice;
                }

                dumpFile << currentStep << " " << summedCount << " " << std::scientific << (scalar_64) summedCount
                        << std::endl;
            }
        }
    };

}

CODE_REGISTER_SPECIES_PLUGIN(plasmasim::ParticleTally<boost::mpl::_1>);
