

#if (ENABLE_PARTICLE_MESH_DATA == 1)
#    include "plasmasim/defines.hpp"
#    include "plasmasim/particles/filter/filter.hpp"
#    include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#    include "plasmasim/plugins/SpaceMomentumHist/PhaseAxis.hpp"
#    include "plasmasim/plugins/SpaceMomentumHist/HostBufferWriterOpenPMD.hpp"
#    include "plasmasim/plugins/SpaceMomentumHist/RangePair.hpp"
#    include "plasmasim/plugins/SpaceMomentumHist/SpaceMomentumFunctors.hpp"
#    include "plasmasim/plugins/PluginCatalog.hpp"
#    include "plasmasim/plugins/common/particleMeshDataFileSuffix.hpp"
#    include "plasmasim/plugins/misc/misc.hpp"
#    include "plasmasim/plugins/multi/multi.hpp"
#    include "plasmasim/traits/frame/MassAccessor.hpp"

#    include <acclib/communication/comm_shared_defs.hpp>
#    include <acclib/workerTeam/workerTeam.hpp>
#    include <acclib/mappings/simulation/Filesystem.hpp>
#    include <acclib/math/Vector.hpp>
#    include <acclib/mpi/MPISubgroupReducer.hpp>
#    include <acclib/mpi/reductionStrategies/Reduce.hpp>
#    include <acclib/moduleSystem/ITriggerable.hpp>
#    include <acclib/traits/FlagPresence.hpp>
#    include <acclib/traits/CarriesIdentifiers.hpp>

#    include <memory>
#    include <string>
#    include <utility>

#    include <mpi.h>

namespace plasmasim
{
    using namespace acclib;
    namespace po = boost::program_options;

    template<class T_WeightFunctor, class T_ParticleGroup>
    class SpaceMomentumHist : public plugins::multi::IVariant
    {
    public:
        typedef T_WeightFunctor WeightFunctor;
        typedef T_ParticleGroup Species;

        struct Help : public plugins::multi::IVariantFactory
        {
            std::shared_ptr<IVariant> create(
                std::shared_ptr<IVariantFactory>& help,
                size_t const id,
                TilingDesc* cellSetup) override
            {
                return std::shared_ptr<IVariant>(
                    new SpaceMomentumHist<T_WeightFunctor, Species>(help, id, cellSetup));
            }

            template<typename T>
            using Op = typename particles::traits::GenerateSolversIfSpeciesSuitable<T, Species>::type;
            using SuitableFilters = acclib::mp_flatten<acclib::mp_transform<Op, particles::filter::ParticleFilterSet>>;

            plugins::multi::Option<std::string> triggerInterval = {"period", "notify period"};
            plugins::multi::Option<std::string> filter = {"filter", "particle filter: "};

            plugins::multi::Option<std::string> space_option = {"space", "spatial component (x, y, z)"};
            plugins::multi::Option<std::string> momentum_component = {"momentum", "momentum component (px, py, pz)"};
            plugins::multi::Option<scalar_X> momentum_min_option = {"min", "min range momentum [m_species c]"};
            plugins::multi::Option<scalar_X> momentum_max_option = {"max", "max range momentum [m_species c]"};

            plugins::multi::Option<std::string> file_ext_option
                = {"ext",
                   "openPMD filename extension (this controls the"
                   "backend drawn by the openPMD API)",
                   openPMD::selectFileSuffix().c_str()};

            plugins::multi::Option<std::string> json_option
                = {"json", "advanced (backend) configuration for openPMD in JSON format", "{}"};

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

                space_option.declareOptions(desc, parentPrefix + prefix);
                momentum_component.declareOptions(desc, parentPrefix + prefix);
                momentum_min_option.declareOptions(desc, parentPrefix + prefix);
                momentum_max_option.declareOptions(desc, parentPrefix + prefix);
                file_ext_option.declareOptions(desc, parentPrefix + prefix);
                json_option.declareOptions(desc, parentPrefix + prefix);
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
                if(triggerInterval.size() != space_option.size())
                    throw std::runtime_error(
                        name + ": parameter space and period are not used the same number of times");
                if(triggerInterval.size() != momentum_component.size())
                    throw std::runtime_error(
                        name + ": parameter momentum and period are not used the same number of times");
                if(triggerInterval.size() != momentum_min_option.size())
                    throw std::runtime_error(
                        name + ": parameter min and period are not used the same number of times");
                if(triggerInterval.size() != momentum_max_option.size())
                    throw std::runtime_error(
                        name + ": parameter max and period are not used the same number of times");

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

            std::string const name = "SpaceMomentumHist";
            std::string const description = "create phase space of a species";
            std::string const prefix = Species::PageType::getName() + std::string("_phaseSpace");
        };


    private:
        TilingDesc* m_cellLayout = nullptr;

        PhaseAxis plot_axis;
        spaceMomentum::RangePair<scalar_X, scalar_X> momentum_bounds;
        uint32_t spatial_bins;

        std::shared_ptr<Help> m_helpHandle;
        size_t m_instanceId;

        typedef scalar_32 float_Hist;
        using TileCellsLongestEdge = typename acclib::math::CT::max<TileCellSize>::type;

        static constexpr uint32_t sharedMemBudget = 30000;
        static constexpr uint32_t num_momentum_bins = sharedMemBudget / (sizeof(float_Hist) * TileCellsLongestEdge::value);

        std::unique_ptr<HostDeviceStore<float_Hist, 2>> phaseHistogram;

        std::unique_ptr<mpi::MPISubgroupReducer> planeReducer;
        bool isPlaneLeader = false;
        MPI_Comm ioRanksComm = MPI_COMM_NULL;

        template<uint32_t spatial_dir>
        struct BlockLaunchFunctor
        {
            using TSpeciesBox = typename Species::ParticleSpeciesBoxType;

            TSpeciesBox speciesBox;
            acclib::DataAccessor<PitchedAccessor<float_Hist, 2>> histBox;
            uint32_t momentum_elem;
            spaceMomentum::RangePair<scalar_X, scalar_X> momentum_bounds;
            TilingDesc cellGeometry;

            BlockLaunchFunctor(
                TSpeciesBox const& pb,
                acclib::DataAccessor<PitchedAccessor<float_Hist, 2>> histDeviceBox,
                uint32_t const momentum_dir,
                spaceMomentum::RangePair<scalar_X, scalar_X> const& momentum_limits,
                TilingDesc const& cellSetup)
                : speciesBox(pb)
                , histBox(histDeviceBox)
                , momentum_elem(momentum_dir)
                , momentum_bounds(momentum_limits)
                , cellGeometry(cellSetup)
            {
            }

            template<typename T_Predicate>
            void operator()(T_Predicate const& filter) const
            {
                auto const tiler = makeAreaTiler<acclib::type::INNER + acclib::type::OUTER>(cellGeometry);

                auto blockHistogramFunctor = BlockHistogramFunctor<Species, float_Hist, num_momentum_bins, spatial_dir, T_Predicate>(
                    speciesBox,
                    histBox,
                    momentum_elem,
                    momentum_bounds,
                    filter);
                ACCLIB_LOCKSTEP_KERNEL(blockHistogramFunctor).config(tiler.launchGridExtent(), speciesBox)(tiler);
            }
        };

    public:
        static std::shared_ptr<plugins::multi::IVariantFactory> buildHelp()
        {
            return std::shared_ptr<plugins::multi::IVariantFactory>(new Help{});
        }

        SpaceMomentumHist(std::shared_ptr<plugins::multi::IVariantFactory>& help, size_t const id, TilingDesc* cellSetup)
            : m_cellLayout(cellSetup)
            , m_helpHandle(std::static_pointer_cast<Help>(help))
            , m_instanceId(id)
        {
            scalar_X species_momentum_unit(
                traits::frame::particleMassOf<typename Species::PageType>() * sim.scaledUnits.getLightVelocity());

            momentum_bounds.first = m_helpHandle->momentum_min_option.get(id) * species_momentum_unit;
            momentum_bounds.second = m_helpHandle->momentum_max_option.get(id) * species_momentum_unit;
            uint32_t space_index;
            if(m_helpHandle->space_option.get(id) == "x")
                space_index = PhaseAxis::x;
            else if(m_helpHandle->space_option.get(id) == "y")
                space_index = PhaseAxis::y;
            else if(m_helpHandle->space_option.get(id) == "z")
                space_index = PhaseAxis::z;
            else
                throw ModuleException("[ExtensionType] [" + m_helpHandle->readOptionPrefix() + "] space must be x, y or z");

            uint32_t momentum_index = PhaseAxis::px;
            if(m_helpHandle->momentum_component.get(id) == "px")
                momentum_index = PhaseAxis::px;
            else if(m_helpHandle->momentum_component.get(id) == "py")
                momentum_index = PhaseAxis::py;
            else if(m_helpHandle->momentum_component.get(id) == "pz")
                momentum_index = PhaseAxis::pz;
            else
                throw ModuleException("[ExtensionType] [" + m_helpHandle->readOptionPrefix() + "] momentum must be px, py or pz");

            plot_axis.momentum = momentum_index;
            plot_axis.space = space_index;

            bool isElementValid = true;

            if constexpr(spatialDims == AXES2)
                if(space_index == PhaseAxis::z)
                {
                    std::cerr << "[ExtensionType] [" + m_helpHandle->readOptionPrefix() + "] Skip requested output for "
                              << m_helpHandle->space_option.get(id) << m_helpHandle->momentum_component.get(id) << std::endl;
                    isElementValid = false;
                }

            if(isElementValid)
            {
                uint32_t const plane_axis = plot_axis.space;

                this->spatial_bins = this->m_cellLayout->getCellLayout().coreExtentND()[plane_axis];

                auto const num_momentum_bins_copy = this->num_momentum_bins;
                this->phaseHistogram
                    = std::make_unique<HostDeviceStore<float_Hist, 2>>(NdVector<2>(num_momentum_bins_copy, spatial_bins));

                acclib::DomainDecomposer<spatialDims>& gc = acclib::Environment<spatialDims>::get().DomainDecomposer();
                acclib::math::SizeVector<spatialDims> gpuCounts = gc.getDeviceCounts();
                acclib::math::Int<spatialDims> gpuCoords = gc.getRankCoord();

                acclib::math::SizeVector<spatialDims> transversePlaneSize(gpuCounts);
                transversePlaneSize[this->plot_axis.space] = 1;

                for(int planeSlot = 0; planeSlot <= (int) gpuCounts[this->plot_axis.space]; ++planeSlot)
                {
                    auto reduceHandle = std::make_unique<mpi::MPISubgroupReducer>();
                    bool isReduceMember = (gpuCoords[this->plot_axis.space] == planeSlot);

                    reduceHandle->participate(isReduceMember);
                    if(isReduceMember)
                    {
                        this->isPlaneLeader = reduceHandle->isResultReady(::acclib::mpi::reductionStrategies::Reduce{});
                        this->planeReducer = std::move(reduceHandle);
                    }
                }

                {
                    std::vector<int> planeLeaderRanks(gc.getWorldSize(), -1);
                    int myLeaderRank = gc.getRankInWorld() * this->isPlaneLeader - (!this->isPlaneLeader);

                    eventHub::currentTransactionEvent().awaitTaskDone();
                    MPI_Group all_ranks_group, plane_group;
                    REQUIRE_MPI_SUCCESS(MPI_Allgather(
                        &myLeaderRank,
                        1,
                        MPI_INT,
                        planeLeaderRanks.data(),
                        1,
                        MPI_INT,
                        MPI_COMM_WORLD));

                    std::sort(planeLeaderRanks.begin(), planeLeaderRanks.end());
                    std::vector<int> ranks(
                        std::lower_bound(planeLeaderRanks.begin(), planeLeaderRanks.end(), 0),
                        planeLeaderRanks.end());

                    if(static_cast<int>(gc.getRankInWorld()) == ranks.front())
                    {
                        acclib::Filesystem::get().makeSharedDirectory("spaceMomentum");
                    }

                    REQUIRE_MPI_SUCCESS(MPI_Comm_group(MPI_COMM_WORLD, &all_ranks_group));
                    REQUIRE_MPI_SUCCESS(MPI_Group_incl(all_ranks_group, ranks.size(), ranks.data(), &plane_group));
                    REQUIRE_MPI_SUCCESS(MPI_Comm_create(MPI_COMM_WORLD, plane_group, &ioRanksComm));
                    REQUIRE_MPI_SUCCESS(MPI_Group_free(&plane_group));
                    REQUIRE_MPI_SUCCESS(MPI_Group_free(&all_ranks_group));
                }

                Environment<>::get().ModuleConnector().setTriggerPeriod(this, m_helpHandle->triggerInterval.get(id));
            }
        }

        virtual ~SpaceMomentumHist()
        {
            if(ioRanksComm != MPI_COMM_NULL)
            {
                eventHub::currentTransactionEvent().awaitTaskDone();
                REQUIRE_MPI_SUCCESS_NO_EXCEPT(MPI_Comm_free(&ioRanksComm));
            }
        }

        void notify(uint32_t currentStep) override
        {
            phaseHistogram->getDeviceStore().setValue(float_Hist(0.0));

            if(this->plot_axis.space == PhaseAxis::x)
                computeHistogram<PhaseAxis::x>(currentStep);
            else if(this->plot_axis.space == PhaseAxis::y)
                computeHistogram<PhaseAxis::y>(currentStep);

            if constexpr(spatialDims == AXES3)
                if(this->plot_axis.space == PhaseAxis::z)
                    computeHistogram<PhaseAxis::z>(currentStep);

            this->phaseHistogram->downloadToHost();
            auto bufferExtent = this->phaseHistogram->getDeviceStore().maxExtentND();

            auto reducedHostBuffer = HostStore<float_Hist, 2>(this->phaseHistogram->getDeviceStore().maxExtentND());

            eventHub::currentTransactionEvent().awaitTaskDone();

            (*planeReducer)(
                acclib::math::operation::Add(),
                reducedHostBuffer.data(),
                this->phaseHistogram->getHostStore().data(),
                bufferExtent.componentProduct(),
                mpi::reductionStrategies::Reduce());

            eventHub::currentTransactionEvent().awaitTaskDone();

            if(!this->isPlaneLeader)
                return;

            scalar_64 const UNIT_CUBE_VOLUME = sim.unit.length() * sim.unit.length() * sim.unit.length();
            scalar_64 const unit = sim.unit.charge() / UNIT_CUBE_VOLUME;

            scalar_64 const momentum_unit = sim.unit.mass() * sim.unit.speed();

            HostBufferWriter hostBufferWriter;

            if(this->ioRanksComm != MPI_COMM_NULL)
                hostBufferWriter(
                    reducedHostBuffer,
                    this->plot_axis,
                    this->momentum_bounds,
                    momentum_unit,
                    unit,
                    Species::PageType::getName() + "_" + m_helpHandle->filter.get(m_instanceId),
                    m_helpHandle->file_ext_option.get(m_instanceId),
                    m_helpHandle->json_option.get(m_instanceId),
                    currentStep,
                    this->ioRanksComm);
        }

        void restart(uint32_t restartIteration, std::string const& resumeFolder) override
        {
        }

        void checkpoint(uint32_t currentStep, std::string const& checkpointFolder) override
        {
        }

        template<uint32_t spatial_dir>
        void computeHistogram(uint32_t const currentStep)
        {
            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            auto particles = dc.get<Species>(Species::PageType::getName());

            BlockLaunchFunctor<spatial_dir> blockLaunchFunctor(
                particles->getDevicePtclBox(),
                phaseHistogram->getDeviceStore().getAccessor(),
                this->plot_axis.momentum,
                this->momentum_bounds,
                *this->m_cellLayout);

            auto launchBinding = std::bind(
                blockLaunchFunctor,
                std::placeholders::_1);

            auto globalIdSource = dc.get<IdAllocator>("nextJobId");

            meta::IndexSweep<typename Help::SuitableFilters, plugins::misc::RunIfFilterMatches<boost::mpl::_1>>{}(
                m_helpHandle->filter.get(m_instanceId),
                currentStep,
                globalIdSource->getDeviceCounter(),
                launchBinding);
        }
    };

    namespace particles
    {
        namespace traits
        {
            template<typename T_ParticleGroup, typename T_WeightFunctor, typename T_AnySpecies>
            struct SpeciesSuitableForSolver<T_ParticleGroup, SpaceMomentumHist<T_WeightFunctor, T_AnySpecies>>
            {
                using PageType = typename T_ParticleGroup::PageType;

                using NeededIdentifiers = MakeList_t<weighting, position<>, momentum>;

                using SpeciesCarriesIdentifiers =
                    typename acclib::traits::CarriesIdentifiers<PageType, NeededIdentifiers>::type;

                using SpeciesCarriesMass = typename acclib::traits::FlagPresence<PageType, relativeMass<>>::type;
                using SpeciesCarriesCharge = typename acclib::traits::FlagPresence<PageType, relativeCharge<>>::type;

                using type = acclib::mp_and<SpeciesCarriesIdentifiers, SpeciesCarriesMass, SpeciesCarriesCharge>;
            };
        }
    }
}

CODE_REGISTER_SPECIES_PLUGIN(
    plasmasim::plugins::multi::Master<
        plasmasim::SpaceMomentumHist<plasmasim::particles::shapes::Counter::ChargeDepositShape, boost::mpl::_1>>);
#endif
