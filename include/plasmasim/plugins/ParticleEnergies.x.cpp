

#include "plasmasim/algorithms/KineticEnergy.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/traits/GenerateSolversIfSpeciesSuitable.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#include "plasmasim/plugins/PluginCatalog.hpp"
#include "plasmasim/plugins/common/textCheckpointIO.hpp"
#include "plasmasim/plugins/misc/misc.hpp"
#include "plasmasim/plugins/multi/multi.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/Reduce.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/CarriesIdentifiers.hpp>

#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

namespace plasmasim
{
    struct KernelParticleEnergies
    {
        template<typename T_PtclBox, typename T_DeviceBox, typename T_Tiling, typename T_Executor, typename T_Predicate>
        DEVICE_INLINE void operator()(T_Executor const& worker, T_PtclBox pb, T_DeviceBox gEnergyPair, T_Tiling tiler, T_Predicate filter)
            const
        {
            ACCLIB_SMEM(worker, shmKinetic, scalar_X);
            ACCLIB_SMEM(worker, shmEnergy, scalar_X);

            scalar_X localKinetic(0.0);
            scalar_X localKineticEnergy(0.0);

            auto leaderOnly = workerTeam::makeLeader(worker);

            leaderOnly(
                [&]()
                {
                    shmKinetic = scalar_X(0.0);
                    shmEnergy = scalar_X(0.0);
                });

            worker.sync();

            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));

            auto particleLoop = acclib::particles::algorithm::acc::makeIndexSweep(worker, pb, linearTileIdx);

            if(!particleLoop.hasPtcls())
                return;

            auto accSelector = filter(worker, linearTileIdx - tiler.getGuardingTileCells());

            particleLoop(
                [&accSelector, &localKinetic, &localKineticEnergy](auto const& laneExecutor, auto& particle)
                {
                    if(accSelector(laneExecutor, particle))
                    {
                        vec3_X const mom = particle[momentum_];
                        scalar_X const momentumSq = acclib::math::euclideanNormSq(mom);
                        scalar_X const weighting = particle[weighting_];
                        scalar_X const mass = plasmasim::traits::attribute::particleMassOf(weighting, particle);
                        scalar_X const c2 = sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity();

                        localKinetic += KineticEnergy<>()(mom, mass);

                        localKineticEnergy += math::sqrt(momentumSq + mass * mass * c2) * sim.scaledUnits.getLightVelocity();
                    }
                });

            alpaka::atomicAdd(worker.getAccelerator(), &shmKinetic, localKinetic, ::alpaka::hierarchy::Threads{});
            alpaka::atomicAdd(worker.getAccelerator(), &shmEnergy, localKineticEnergy, ::alpaka::hierarchy::Threads{});

            worker.sync();

            leaderOnly(

                [&]()
                {
                    alpaka::atomicAdd(
                        worker.getAccelerator(),
                        &(gEnergyPair[0]),
                        static_cast<scalar_64>(shmKinetic),
                        ::alpaka::hierarchy::Blocks{});
                    alpaka::atomicAdd(
                        worker.getAccelerator(),
                        &(gEnergyPair[1]),
                        static_cast<scalar_64>(shmEnergy),
                        ::alpaka::hierarchy::Blocks{});
                });
        }
    };

    template<typename SpeciesStorageType>
    class ParticleEnergies : public plugins::multi::IVariant
    {
    public:
        struct Help : public plugins::multi::IVariantFactory
        {
            std::shared_ptr<IVariant> create(
                std::shared_ptr<IVariantFactory>& help,
                size_t const id,
                TilingDesc* cellSetup) override
            {
                return std::make_shared<ParticleEnergies<SpeciesStorageType>>(help, id, cellSetup);
            }

            template<typename T>
            using Op = typename particles::traits::GenerateSolversIfSpeciesSuitable<T, SpeciesStorageType>::type;
            using SuitableFilters = acclib::mp_flatten<acclib::mp_transform<Op, particles::filter::ParticleFilterSet>>;

            plugins::multi::Option<std::string> triggerInterval
                = {"period",
                   "compute kinetic and total energyScale [for each n-th step] enable plugin by setting a non-zero value"};
            plugins::multi::Option<std::string> filter = {"filter", "particle filter: "};

            std::string joinedFilterLabels;
            std::vector<std::string> acceptedFilters;

            void declareOptions(
                boost::program_options::options_description& desc,
                std::string const& parentPrefix = std::string{}) override
            {
                meta::IndexSweep<SuitableFilters, plugins::misc::FilterNameCollector<boost::mpl::_1>> getSuitableFilterNames;
                getSuitableFilterNames(acceptedFilters);

                joinedFilterLabels = plugins::misc::joinWithSeparator(acceptedFilters, ", ");

                triggerInterval.declareOptions(desc, parentPrefix + prefix);
                filter.declareOptions(desc, parentPrefix + prefix, std::string("[") + joinedFilterLabels + "]");
            }

            void expandOptions(
                boost::program_options::options_description& desc,
                std::string const& parentPrefix = std::string{}) override
            {
            }

            void checkOptionValues() override
            {
                if(triggerInterval.size() != filter.size())
                    throw std::runtime_error(
                        name + ": parameter filter and period are not used the same number of times");

                for(auto const& requestedFilter : filter)
                {
                    if(std::find(acceptedFilters.begin(), acceptedFilters.end(), requestedFilter) == acceptedFilters.end())
                    {
                        throw std::runtime_error(name + ": unknown filter '" + requestedFilter + "'");
                    }
                }
            }

            size_t countInstances() const override
            {
                return triggerInterval.size();
            }

            std::string getDescription() const override
            {
                return description;
            }

            std::string readOptionPrefix() const
            {
                return prefix;
            }

            std::string getName() const override
            {
                return name;
            }

            std::string const name = "ParticleEnergies";
            std::string const description = "calculate the energyScale of a species";
            std::string const prefix = SpeciesStorageType::PageType::getName() + std::string("_energy");
        };

        static std::shared_ptr<plugins::multi::IVariantFactory> buildHelp()
        {
            return std::make_shared<Help>();
        }

        ParticleEnergies(std::shared_ptr<plugins::multi::IVariantFactory>& help, size_t const id, TilingDesc* cellSetup)
            : m_cellLayout(cellSetup)
            , m_helpHandle(std::static_pointer_cast<Help>(help))
            , m_instanceId(id)
        {
            filename = m_helpHandle->readOptionPrefix() + "_" + m_helpHandle->filter.get(m_instanceId) + ".dat";

            emitOnThisRank = reduce.isResultReady(mpi::reductionStrategies::Reduce());

            gEnergyPair = std::make_unique<GridStore<scalar_64, AXES1>>(NdVector<AXES1>(2));

            if(emitOnThisRank)
            {
                dumpFile.open(filename.c_str(), std::ofstream::out | std::ostream::trunc);

                if(!dumpFile)
                {
                    std::cerr << "Can't open file [" << filename << "] for output, diasble plugin output. "
                              << std::endl;
                    emitOnThisRank = false;
                }

                dumpFile << "#step Ekin_Joule E_Joule"
                        << " \n";
            }

            Environment<>::get().ModuleConnector().setTriggerPeriod(this, m_helpHandle->triggerInterval.get(id));
        }

        ~ParticleEnergies() override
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

        void notify(uint32_t currentStep) override
        {
            computeParticleEnergies<INNER + OUTER>(currentStep);
        }

        void restart(uint32_t restartIteration, std::string const& resumeFolder) override
        {
            if(!emitOnThisRank)
                return;

            emitOnThisRank = loadTextCheckpoint(filename, restartIteration, resumeFolder, dumpFile);
        }

        void checkpoint(uint32_t currentStep, std::string const& checkpointFolder) override
        {
            if(!emitOnThisRank)
                return;

            saveTextCheckpoint(filename, currentStep, checkpointFolder, dumpFile);
        }

    private:
        template<uint32_t REGION>
        void computeParticleEnergies(uint32_t currentStep)
        {
            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

            auto particles = dc.get<SpeciesStorageType>(SpeciesStorageType::PageType::getName());

            gEnergyPair->getDeviceStore().setValue(0.0);

            auto const tiler = makeAreaTiler<REGION>(*m_cellLayout);

            auto kernel = ACCLIB_LOCKSTEP_KERNEL(KernelParticleEnergies{}).config(tiler.launchGridExtent(), *particles);
            auto accumulationKernel = std::bind(
                kernel,
                particles->getDevicePtclBox(),
                gEnergyPair->getDeviceStore().getAccessor(),
                tiler,
                std::placeholders::_1);

            auto globalIdSource = dc.get<IdAllocator>("nextJobId");

            meta::IndexSweep<typename Help::SuitableFilters, plugins::misc::RunIfFilterMatches<boost::mpl::_1>>{}(
                m_helpHandle->filter.get(m_instanceId),
                currentStep,
                globalIdSource->getDeviceCounter(),
                accumulationKernel);

            gEnergyPair->downloadToHost();

            scalar_64 summedEnergyPair[2];

            reduce(
                acclib::math::operation::Add(),
                summedEnergyPair,
                gEnergyPair->getHostStore().data(),
                2,
                mpi::reductionStrategies::Reduce());

            if(emitOnThisRank)
            {
                using dbl = std::numeric_limits<scalar_64>;

                dumpFile.precision(dbl::digits10);
                dumpFile << currentStep << " " << std::scientific << summedEnergyPair[0] * sim.unit.energyScale() << " "
                        << summedEnergyPair[1] * sim.unit.energyScale() << std::endl;
            }
        }

        std::unique_ptr<GridStore<scalar_64, AXES1>> gEnergyPair;

        TilingDesc* m_cellLayout;

        std::string filename;

        std::ofstream dumpFile;

        bool emitOnThisRank = false;

        mpi::MPISubgroupReducer reduce;

        std::shared_ptr<Help> m_helpHandle;
        size_t m_instanceId;
    };

    namespace particles
    {
        namespace traits
        {
            template<typename T_ParticleGroup, typename T_AnySpecies>
            struct SpeciesSuitableForSolver<T_ParticleGroup, ParticleEnergies<T_AnySpecies>>
            {
                using PageType = typename T_ParticleGroup::PageType;

                using NeededIdentifiers = MakeList_t<weighting, momentum>;

                using SpeciesCarriesIdentifiers =
                    typename acclib::traits::CarriesIdentifiers<PageType, NeededIdentifiers>::type;

                using SpeciesCarriesFlags = typename acclib::traits::FlagPresence<PageType, relativeMass<>>::type;

                using type = acclib::mp_and<SpeciesCarriesIdentifiers, SpeciesCarriesFlags>;
            };
        }
    }
}

CODE_REGISTER_SPECIES_PLUGIN(plasmasim::plugins::multi::Master<plasmasim::ParticleEnergies<boost::mpl::_1>>);
