
#include "common/textCheckpointIO.hpp"
#include "plasmasim/algorithms/LorentzFactor.hpp"
#include "plasmasim/algorithms/KineticEnergy.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/traits/GenerateSolversIfSpeciesSuitable.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#include "plasmasim/plugins/IMappedPlugin.hpp"
#include "plasmasim/plugins/PluginCatalog.hpp"
#include "plasmasim/plugins/misc/misc.hpp"
#include "plasmasim/plugins/multi/multi.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/dimensions/NdVector.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/Reduce.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/CarriesIdentifiers.hpp>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace plasmasim
{
    using namespace acclib;

    namespace po = boost::program_options;

    struct EnergyBinning
    {
        int binCount;
        scalar_X lowerEnergy;
        scalar_X upperEnergy;

        HOST_DEVICE_INLINE int binOf(scalar_X const kineticEnergy) const
        {
            int const overflowBin = binCount + 1;
            int histogramIndex
                = math::floor((kineticEnergy - lowerEnergy) / (upperEnergy - lowerEnergy) * static_cast<scalar_X>(binCount))
                  + 1;

            histogramIndex = histogramIndex < overflowBin ? histogramIndex : overflowBin;

            histogramIndex = histogramIndex > 0 ? histogramIndex : 0;
            return histogramIndex;
        }
    };

    struct KernelEnergyHistogram
    {
        template<uint32_t T_workerCount, typename T_Executor, typename T_BinOp>
        DEVICE_INLINE static void forEachBin(T_Executor const& worker, int const paddedBinCount, T_BinOp const& binOp)
        {
            workerTeam::makeIndexSweep<T_workerCount>(worker)(
                [&](uint32_t const linearIdx)
                {
                    for(int i = linearIdx; i < paddedBinCount; i += T_workerCount)
                        binOp(i);
                });
        }

        template<typename T_PtclBox, typename T_BinBufferBox, typename T_Tiling, typename T_Predicate, typename T_Executor>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_PtclBox pb,
            T_BinBufferBox binBuffer,
            EnergyBinning const binning,
            T_Tiling const tiler,
            T_Predicate filter) const
        {
            constexpr uint32_t numWorkers = T_Executor::numWorkers();

            scalar_X* shmBin = ::alpaka::getDynSharedMem<scalar_X>(worker.getAccelerator());

            int const paddedBinCount = binning.binCount + 2;

            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));

            auto particleLoop = acclib::particles::algorithm::acc::makeIndexSweep(worker, pb, linearTileIdx);

            if(!particleLoop.hasPtcls())
                return;

            forEachBin<numWorkers>(worker, paddedBinCount, [&](int const i) { shmBin[i] = scalar_X(0.); });

            worker.sync();

            auto accSelector = filter(worker, linearTileIdx - tiler.getGuardingTileCells());
            scalar_X const particlesPerMacro = scalar_X(sim.unit.nominalNumParticlesPerMacroParticle());

            particleLoop(
                [&accSelector, &shmBin, binning, particlesPerMacro](auto const& laneExecutor, auto& particle)
                {
                    if(accSelector(laneExecutor, particle))
                    {
                        vec3_X const mom = particle[momentum_];
                        scalar_X const weighting = particle[weighting_];
                        scalar_X const mass = plasmasim::traits::attribute::particleMassOf(weighting, particle);

                        scalar_X localKineticEnergy = KineticEnergy<>()(mom, mass);

                        localKineticEnergy /= weighting;

                        int const histogramIndex = binning.binOf(localKineticEnergy);

                        scalar_X const normalizedWeight = weighting / particlesPerMacro;
                        alpaka::atomicAdd(
                            laneExecutor.getAccelerator(),
                            &(shmBin[histogramIndex]),
                            normalizedWeight,
                            ::alpaka::hierarchy::Threads{});
                    }
                });

            worker.sync();

            forEachBin<numWorkers>(
                worker,
                paddedBinCount,
                [&](int const i)
                {
                    alpaka::atomicAdd(
                        worker.getAccelerator(),
                        &(binBuffer[i]),
                        scalar_64(shmBin[i]),
                        ::alpaka::hierarchy::Blocks{});
                });
        }
    };

    template<class SpeciesStorageType>
    class ParticleEnergyHistogram : public plugins::multi::IVariant
    {
    private:
        using FactoryHandle = std::shared_ptr<plugins::multi::IVariantFactory>;
        using BinStore = GridStore<scalar_64, AXES1>;

        struct Help : public plugins::multi::IVariantFactory
        {
            std::shared_ptr<IVariant> create(
                std::shared_ptr<IVariantFactory>& help,
                size_t const id,
                TilingDesc* cellSetup) override
            {
                return std::shared_ptr<IVariant>(new ParticleEnergyHistogram<SpeciesStorageType>(help, id, cellSetup));
            }

            template<typename T>
            using Op = typename particles::traits::GenerateSolversIfSpeciesSuitable<T, SpeciesStorageType>::type;
            using SuitableFilters = acclib::mp_flatten<acclib::mp_transform<Op, particles::filter::ParticleFilterSet>>;

            plugins::multi::Option<std::string> triggerInterval = {"period", "enable plugin [for each n-th step]"};
            plugins::multi::Option<std::string> filter = {"filter", "particle filter: "};
            plugins::multi::Option<int> histogramBinCount = {"binCount", "number of bins for the energyScale range", 1024};
            plugins::multi::Option<scalar_X> lowerEnergy_keV = {"photonEnergyThreshold", "photonEnergyThreshold[in keV]", 0.0};
            plugins::multi::Option<scalar_X> upperEnergy_keV = {"upperEnergyBound", "upperEnergyBound[in keV]"};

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
                histogramBinCount.declareOptions(desc, parentPrefix + prefix);
                lowerEnergy_keV.declareOptions(desc, parentPrefix + prefix);
                upperEnergy_keV.declareOptions(desc, parentPrefix + prefix);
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
                if(triggerInterval.size() != upperEnergy_keV.size())
                    throw std::runtime_error(
                        name + ": parameter upperEnergyBound and period are not used the same number of times");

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

            std::string const name = "ParticleEnergyHistogram";
            std::string const description = "calculate a energyScale histogram of a species";
            std::string const prefix = SpeciesStorageType::PageType::getName() + std::string("_energyHistogram");
        };

        std::unique_ptr<BinStore> binBuffer;
        TilingDesc* m_cellLayout = nullptr;

        std::string filename;

        std::vector<scalar_64> reducedBinValues;

        struct BinRange
        {
            int count;
            int paddedCount;
            scalar_X lower_keV;
            scalar_X upper_keV;
        };
        BinRange bins;

        std::ofstream dumpFile;

        bool emitOnThisRank = false;

        mpi::MPISubgroupReducer reduce;

        std::shared_ptr<Help> m_helpHandle;
        size_t m_instanceId;

    public:
        static FactoryHandle buildHelp()
        {
            return FactoryHandle(new Help{});
        }

        ParticleEnergyHistogram(FactoryHandle& help, size_t const id, TilingDesc* cellSetup)
            : m_cellLayout(cellSetup)
            , m_helpHandle(std::static_pointer_cast<Help>(help))
            , m_instanceId(id)
        {
            filename = m_helpHandle->readOptionPrefix() + "_" + m_helpHandle->filter.get(m_instanceId) + ".dat";

            bins.count = m_helpHandle->histogramBinCount.get(m_instanceId);

            if(bins.count <= 0)
            {
                throw std::runtime_error(
                    std::string("[ExtensionType] [") + m_helpHandle->readOptionPrefix() + "] error since "
                    + m_helpHandle->readOptionPrefix() + ".binCount) must be > 0 (input " + std::to_string(bins.count)
                    + " bins)");
            }

            bins.lower_keV = m_helpHandle->lowerEnergy_keV.get(m_instanceId);
            bins.upper_keV = m_helpHandle->upperEnergy_keV.get(m_instanceId);

            bins.paddedCount = bins.count + 2;

            binBuffer = std::make_unique<BinStore>(NdVector<AXES1>(bins.paddedCount));
            reducedBinValues.resize(bins.paddedCount, 0.0);

            emitOnThisRank = reduce.isResultReady(mpi::reductionStrategies::Reduce());
            if(emitOnThisRank)
                openOutputFile();

            Environment<>::get().ModuleConnector().setTriggerPeriod(this, m_helpHandle->triggerInterval.get(id));
        }

        ~ParticleEnergyHistogram() override
        {
            if(!emitOnThisRank)
                return;

            dumpFile.flush();
            dumpFile << std::endl;
            if(dumpFile.fail())
                std::cerr << "Error on flushing file [" << filename << "]. " << std::endl;
            dumpFile.close();
        }

        void notify(uint32_t currentStep) override
        {
            computeEnergyHistogram<INNER + OUTER>(currentStep);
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
        void openOutputFile()
        {
            dumpFile.open(filename.c_str(), std::ofstream::out | std::ostream::trunc);
            if(!dumpFile)
            {
                std::cerr << "[ExtensionType] [" << m_helpHandle->readOptionPrefix() << "] Can't open file '" << filename
                          << "', output disabled" << std::endl;
                emitOnThisRank = false;
            }
            else
            {
                dumpFile << "#step <" << bins.lower_keV << " ";
                scalar_X binWidth = (bins.upper_keV - bins.lower_keV) / (scalar_32) bins.count;
                for(int i = 1; i < bins.paddedCount - 1; ++i)
                    dumpFile << bins.lower_keV + ((scalar_32) i * binWidth) << " ";

                dumpFile << ">" << bins.upper_keV << " count" << std::endl;
                if(!dumpFile)
                {
                    std::cerr << "[ExtensionType] [" << m_helpHandle->readOptionPrefix() << "] Can't write header to '"
                              << filename << "', output disabled" << std::endl;
                    emitOnThisRank = false;
                }
            }
        }

        template<uint32_t REGION>
        void computeEnergyHistogram(uint32_t currentStep)
        {
            binBuffer->getDeviceStore().setValue(0);

            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            auto particles = dc.get<SpeciesStorageType>(SpeciesStorageType::PageType::getName());
            auto globalIdSource = dc.get<IdAllocator>("nextJobId");

            scalar_X const photonEnergyThreshold = sim.scaledUnits.conv().electronVoltToJoule(bins.lower_keV * 1.0e3);
            scalar_X const upperEnergyBound = sim.scaledUnits.conv().electronVoltToJoule(bins.upper_keV * 1.0e3);

            auto const tiler = makeAreaTiler<REGION>(*m_cellLayout);

            auto kernel = ACCLIB_LOCKSTEP_KERNEL(KernelEnergyHistogram{})
                              .configSharedMem(tiler.launchGridExtent(), *particles, bins.paddedCount * sizeof(scalar_X));

            auto histogramKernel = std::bind(
                kernel,
                particles->getDevicePtclBox(),
                binBuffer->getDeviceStore().getAccessor(),
                EnergyBinning{bins.count, photonEnergyThreshold, upperEnergyBound},
                tiler,
                std::placeholders::_1);

            meta::IndexSweep<typename Help::SuitableFilters, plugins::misc::RunIfFilterMatches<boost::mpl::_1>>{}(
                m_helpHandle->filter.get(m_instanceId),
                currentStep,
                globalIdSource->getDeviceCounter(),
                histogramKernel);

            binBuffer->downloadToHost();

            reduce(
                acclib::math::operation::Add(),
                reducedBinValues.data(),
                binBuffer->getHostStore().data(),
                bins.paddedCount,
                mpi::reductionStrategies::Reduce());


            if(emitOnThisRank)
            {
                using dbl = std::numeric_limits<scalar_64>;

                dumpFile.precision(dbl::digits10);

                scalar_64 particle_tally = 0.0;
                dumpFile << currentStep << " " << std::scientific;

                for(int i = 0; i < bins.paddedCount; ++i)
                {
                    particle_tally += scalar_64(reducedBinValues[i]);
                    dumpFile << std::scientific << (reducedBinValues[i]) * sim.unit.nominalNumParticlesPerMacroParticle()
                            << " ";
                }
                dumpFile << std::scientific << particle_tally * sim.unit.nominalNumParticlesPerMacroParticle()
                        << std::endl;
            }
        }
    };

    namespace particles
    {
        namespace traits
        {
            template<typename T_ParticleGroup, typename T_AnySpecies>
            struct SpeciesSuitableForSolver<T_ParticleGroup, ParticleEnergyHistogram<T_AnySpecies>>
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

CODE_REGISTER_SPECIES_PLUGIN(plasmasim::plugins::multi::Master<plasmasim::ParticleEnergyHistogram<boost::mpl::_1>>);
