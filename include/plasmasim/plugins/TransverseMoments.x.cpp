
#include "plasmasim/algorithms/KineticEnergy.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/traits/GenerateSolversIfSpeciesSuitable.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#include "plasmasim/plugins/PluginCatalog.hpp"
#include "plasmasim/plugins/common/textCheckpointIO.hpp"
#include "plasmasim/plugins/misc/misc.hpp"
#include "plasmasim/plugins/multi/multi.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/kernel/atomic.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/Reduce.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/CarriesIdentifiers.hpp>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace plasmasim
{
    template<typename T_DeviceBox>
    struct RowMomentBoxes
    {
        T_DeviceBox momSq;
        T_DeviceBox posSq;
        T_DeviceBox momPosProd;
        T_DeviceBox electronCount;
    };

    struct KernelTransverseMoments
    {
        template<typename T_PtclBox, typename T_DeviceBox, typename T_Tiling, typename T_Executor, typename T_Predicate>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_PtclBox pb,
            RowMomentBoxes<T_DeviceBox> rowSums,
            NdVector<spatialDims> globalOrigin,
            int const localExtentY,
            T_Tiling tiler,
            T_Predicate filter) const
        {
            ACCLIB_SMEM(worker, shmMomSq, memory::Array<scalar_X, TileCellSize::y::value>);
            ACCLIB_SMEM(worker, shmPosSq, memory::Array<scalar_X, TileCellSize::y::value>);
            ACCLIB_SMEM(worker, shmMomPosProd, memory::Array<scalar_X, TileCellSize::y::value>);
            ACCLIB_SMEM(worker, shmElectronCount, memory::Array<scalar_X, TileCellSize::y::value>);

            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));

            auto particleLoop = acclib::particles::algorithm::acc::makeIndexSweep(worker, pb, linearTileIdx);

            if(!particleLoop.hasPtcls())
                return;

            auto forEachTileInY = workerTeam::makeIndexSweep<TileCellSize::y::value>(worker);

            forEachTileInY(
                [&](uint32_t const linearIdx)
                {
                    shmMomSq[linearIdx] = 0.0_X;
                    shmPosSq[linearIdx] = 0.0_X;
                    shmMomPosProd[linearIdx] = 0.0_X;
                    shmElectronCount[linearIdx] = 0.0_X;
                });

            worker.sync();

            auto const localTileIdx = linearTileIdx - tiler.getGuardingTileCells();
            auto const localTileCellStart = localTileIdx * TilingDesc::TileCellSize::toRuntimeVector();
            auto accSelector = filter(worker, localTileIdx);

            auto const addToRow = [&](auto const& laneExecutor,
                                      int const tile_row,
                                      scalar_X const normalizedWeight,
                                      scalar_X const momX,
                                      scalar_X const xCoord)
            {
                alpaka::atomicAdd(
                    laneExecutor.getAccelerator(),
                    &(shmElectronCount[tile_row]),
                    normalizedWeight,
                    ::alpaka::hierarchy::Threads{});
                alpaka::atomicAdd(
                    laneExecutor.getAccelerator(),
                    &(shmMomSq[tile_row]),
                    momX * momX * normalizedWeight,
                    ::alpaka::hierarchy::Threads{});
                alpaka::atomicAdd(
                    laneExecutor.getAccelerator(),
                    &(shmPosSq[tile_row]),
                    xCoord * xCoord * normalizedWeight,
                    ::alpaka::hierarchy::Threads{});
                alpaka::atomicAdd(
                    laneExecutor.getAccelerator(),
                    &(shmMomPosProd[tile_row]),
                    momX * xCoord * normalizedWeight,
                    ::alpaka::hierarchy::Threads{});
            };

            particleLoop(
                [&accSelector, &globalOrigin, &localTileCellStart, &addToRow](auto const& laneExecutor, auto& particle)
                {
                    if(accSelector(laneExecutor, particle))
                    {
                        scalar_X const weighting = particle[weighting_];
                        scalar_X const normalizedWeight
                            = weighting / scalar_X(sim.unit.nominalNumParticlesPerMacroParticle());
                        vec3_X const mom = particle[momentum_] / weighting;
                        vecD_X const pos = particle[position_];
                        int const tileCellCoord = particle[cellInTile_];
                        NdVector<spatialDims> const pageCellOffset
                            = acclib::math::linearToNdCoords(TilingDesc::TileCellSize::toRuntimeVector(), tileCellCoord);
                        auto const globalCellCoord = globalOrigin + localTileCellStart + pageCellOffset;
                        scalar_X const xCoord = (scalar_X(globalCellCoord.x()) + pos.x()) * sim.scaledUnits.getCellExtent().x();

                        addToRow(laneExecutor, pageCellOffset.y(), normalizedWeight, mom.x(), xCoord);
                    }
                });

            worker.sync();

            int const gTileRowStart = localTileCellStart.y();
            auto const flushRow = [&](auto& globalRows, auto const& sharedRows, uint32_t const linearIdx)
            {
                alpaka::atomicAdd(
                    worker.getAccelerator(),
                    &(globalRows[gTileRowStart + linearIdx]),
                    static_cast<scalar_64>(sharedRows[linearIdx]),
                    ::alpaka::hierarchy::Blocks{});
            };

            forEachTileInY(
                [&](uint32_t const linearIdx)
                {
                    flushRow(rowSums.momSq, shmMomSq, linearIdx);
                    flushRow(rowSums.posSq, shmPosSq, linearIdx);
                    flushRow(rowSums.momPosProd, shmMomPosProd, linearIdx);
                    flushRow(rowSums.electronCount, shmElectronCount, linearIdx);
                });
        }
    };

    template<typename SpeciesStorageType>
    class CalcTransverseMoments : public plugins::multi::IVariant
    {
        //! per-row sums along y, one entry per local cell row
        using RowSums = GridStore<scalar_64, AXES1>;
        using HostRowSums = acclib::HostStore<scalar_64, AXES1>;

    public:
        struct Help : public plugins::multi::IVariantFactory
        {
            std::shared_ptr<IVariant> create(
                std::shared_ptr<IVariantFactory>& help,
                size_t const id,
                TilingDesc* cellSetup) override
            {
                return std::shared_ptr<IVariant>(new CalcTransverseMoments<SpeciesStorageType>(help, id, cellSetup));
            }

            template<typename T>
            using Op = typename particles::traits::GenerateSolversIfSpeciesSuitable<T, SpeciesStorageType>::type;
            using SuitableFilters = acclib::mp_flatten<acclib::mp_transform<Op, particles::filter::ParticleFilterSet>>;

            plugins::multi::Option<std::string> triggerInterval
                = {"period", "compute slice emittance[for each n-th step] enable plugin by setting a non-zero value"};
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

            std::string const name = "CalcTransverseMoments";
            std::string const description = "calculate the slice emittance of a species";
            std::string const prefix = SpeciesStorageType::PageType::getName() + std::string("_emittance");
        };

        static std::shared_ptr<plugins::multi::IVariantFactory> buildHelp()
        {
            return std::shared_ptr<plugins::multi::IVariantFactory>(new Help{});
        }

        CalcTransverseMoments(std::shared_ptr<plugins::multi::IVariantFactory>& help, size_t const id, TilingDesc* cellSetup)
            : m_cellLayout(cellSetup)
            , m_helpHandle(std::static_pointer_cast<Help>(help))
            , m_instanceId(id)
        {
            filename = m_helpHandle->readOptionPrefix() + "_" + m_helpHandle->filter.get(m_instanceId) + ".dat";

            constexpr uint32_t plane_axis = 1u;

            acclib::DomainDecomposer<spatialDims>& gc = acclib::Environment<spatialDims>::get().DomainDecomposer();
            acclib::math::SizeVector<spatialDims> gpuCounts = gc.getDeviceCounts();
            acclib::math::Int<spatialDims> gpuCoords = gc.getRankCoord();

            acclib::math::SizeVector<spatialDims> transversePlaneSize(gpuCounts);
            transversePlaneSize[plane_axis] = 1;

            eventHub::currentTransactionEvent().awaitTaskDone();


            for(int planeSlot = 0; planeSlot <= (int) gpuCounts[plane_axis]; ++planeSlot)
            {
                auto reduceHandle = std::make_unique<mpi::MPISubgroupReducer>();
                bool isReduceMember = (gpuCoords[plane_axis] == planeSlot);

                reduceHandle->participate(isReduceMember);
                if(isReduceMember)
                {
                    this->m_plane.isLeader = reduceHandle->isResultReady(::acclib::mpi::reductionStrategies::Reduce{});
                    this->m_plane.reducer = std::move(reduceHandle);
                }
            }

            {
                std::vector<int> planeLeaderRanks(gc.getWorldSize(), -1);
                int myLeaderRank = gc.getRankInWorld() * m_plane.isLeader - (!m_plane.isLeader);

                eventHub::currentTransactionEvent().awaitTaskDone();
                MPI_Group all_ranks_group, plane_group;
                REQUIRE_MPI_SUCCESS(MPI_Allgather(
                    &myLeaderRank,
                    1,
                    MPI_INT,
                    planeLeaderRanks.data(),
                    1,
                    MPI_INT,
                    gc.getCommLink().getCartComm()));

                std::sort(planeLeaderRanks.begin(), planeLeaderRanks.end());
                std::vector<int> ranks(
                    std::lower_bound(planeLeaderRanks.begin(), planeLeaderRanks.end(), 0),
                    planeLeaderRanks.end());

                REQUIRE_MPI_SUCCESS(MPI_Comm_group(gc.getCommLink().getCartComm(), &all_ranks_group));
                REQUIRE_MPI_SUCCESS(MPI_Group_incl(all_ranks_group, ranks.size(), ranks.data(), &plane_group));
                REQUIRE_MPI_SUCCESS(MPI_Comm_create(gc.getCommLink().getCartComm(), plane_group, &m_plane.comm));
                REQUIRE_MPI_SUCCESS(MPI_Group_free(&plane_group));
                REQUIRE_MPI_SUCCESS(MPI_Group_free(&all_ranks_group));
            }

            int rankInGather = -1;
            if(m_plane.comm != MPI_COMM_NULL)
                REQUIRE_MPI_SUCCESS(MPI_Comm_rank(m_plane.comm, &rankInGather));
            emitOnThisRank = (rankInGather == 0);

            GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
            gMomSq = std::make_unique<RowSums>(NdVector<AXES1>(gridPartition.getLocalRegion().size.y()));
            gPosSq = std::make_unique<RowSums>(NdVector<AXES1>(gridPartition.getLocalRegion().size.y()));
            gMomPosProd = std::make_unique<RowSums>(NdVector<AXES1>(gridPartition.getLocalRegion().size.y()));
            gElectronCount = std::make_unique<RowSums>(NdVector<AXES1>(gridPartition.getLocalRegion().size.y()));

            if(emitOnThisRank)
            {
                dumpFile.open(filename.c_str(), std::ofstream::out | std::ostream::trunc);

                if(!dumpFile)
                {
                    std::cerr << "Can't open file [" << filename << "] for output, diasble plugin output. "
                              << std::endl;
                    emitOnThisRank = false;
                }
            }

            Environment<>::get().ModuleConnector().setTriggerPeriod(this, m_helpHandle->triggerInterval.get(id));
        }

        ~CalcTransverseMoments() override
        {
            if(emitOnThisRank)
            {
                dumpFile.flush() << std::endl;

                if(dumpFile.fail())
                    std::cerr << "Error on flushing file [" << filename << "]. " << std::endl;
                dumpFile.close();
            }
        }

        void notify(uint32_t currentStep) override
        {
            computeTransverseMoments<INNER + OUTER>(currentStep);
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
        void reduceOverPlane(HostRowSums& reduced, RowSums& perRank)
        {
            (*m_plane.reducer)(
                acclib::math::operation::Add(),
                reduced.data(),
                perRank.getHostStore().data(),
                reduced.size(),
                mpi::reductionStrategies::Reduce());
        }

        template<uint32_t REGION>
        void computeTransverseMoments(uint32_t currentStep)
        {
            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

            auto particles = dc.get<SpeciesStorageType>(SpeciesStorageType::PageType::getName());

            gMomSq->getDeviceStore().setValue(0.0);
            gPosSq->getDeviceStore().setValue(0.0);
            gMomPosProd->getDeviceStore().setValue(0.0);
            gElectronCount->getDeviceStore().setValue(0.0);

            auto const tiler = makeAreaTiler<REGION>(*m_cellLayout);

            auto kernel = ACCLIB_LOCKSTEP_KERNEL(KernelTransverseMoments{}).config(tiler.launchGridExtent(), *particles);

            NdVector<spatialDims> partitionExtent(m_cellLayout->getCellLayout().coreExtentND());
            GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
            int const globalExtentY = gridPartition.getGlobalRegion().size.y();
            auto windowRef = WindowSlider::sharedInstance().computeWindow(currentStep);
            NdVector<spatialDims> globalOrigin(gridPartition.getLocalRegion().offset);

            auto accumulationKernel = std::bind(
                kernel,
                particles->getDevicePtclBox(),
                RowMomentBoxes<RowSums::FieldViewType>{
                    gMomSq->getDeviceStore().getAccessor(),
                    gPosSq->getDeviceStore().getAccessor(),
                    gMomPosProd->getDeviceStore().getAccessor(),
                    gElectronCount->getDeviceStore().getAccessor()},
                globalOrigin,
                globalExtentY,
                tiler,
                std::placeholders::_1);

            auto globalIdSource = dc.get<IdAllocator>("nextJobId");

            meta::IndexSweep<typename Help::SuitableFilters, plugins::misc::RunIfFilterMatches<boost::mpl::_1>>{}(
                m_helpHandle->filter.get(m_instanceId),
                currentStep,
                globalIdSource->getDeviceCounter(),
                accumulationKernel);

            gMomSq->downloadToHost();
            gPosSq->downloadToHost();
            gMomPosProd->downloadToHost();
            gElectronCount->downloadToHost();

            auto domainExtentY = gridPartition.getGlobalRegion().size.y();

            HostRowSums reducedMomSq(domainExtentY);
            HostRowSums reducedPosSq(domainExtentY);
            HostRowSums reducedMomPosProd(domainExtentY);
            HostRowSums reducedElectronCount(domainExtentY);
            reducedMomSq.setValue(0.0);
            reducedPosSq.setValue(0.0);
            reducedMomPosProd.setValue(0.0);
            reducedElectronCount.setValue(0.0);

            reduceOverPlane(reducedMomSq, *gMomSq);
            reduceOverPlane(reducedPosSq, *gPosSq);
            reduceOverPlane(reducedMomPosProd, *gMomPosProd);
            reduceOverPlane(reducedElectronCount, *gElectronCount);

            if(!m_plane.isLeader)
                return;


            HostRowSums globalMomSq(globalExtentY);
            HostRowSums globalPosSq(globalExtentY);
            HostRowSums globalMomPosProd(globalExtentY);
            HostRowSums globalElectronCount(globalExtentY);

            int gatherCount = -1;
            REQUIRE_MPI_SUCCESS(MPI_Comm_size(m_plane.comm, &gatherCount));
            std::vector<int> y_origins(gatherCount);
            std::vector<int> y_extents(gatherCount);
            long int const y_origin = gridPartition.getLocalRegion().offset.y();
            int const y_extent = gridPartition.getLocalRegion().size.y();

            REQUIRE_MPI_SUCCESS(MPI_Gather(&y_origin, 1, MPI_INT, y_origins.data(), 1, MPI_INT, 0, m_plane.comm));
            REQUIRE_MPI_SUCCESS(MPI_Gather(&y_extent, 1, MPI_INT, y_extents.data(), 1, MPI_INT, 0, m_plane.comm));

            int gatheredExtentY = 0;
            for(int const rankExtentY : y_extents)
                gatheredExtentY += rankExtentY;

            if(emitOnThisRank)
            {
                ACCLIB_VERIFY_MSG(
                    gatheredExtentY == globalExtentY,
                    std::string(
                        "Number of elements calculated with MPI_Gather and global domain size in Y-direction must "
                        "be equal. ")
                        + std::to_string(gatheredExtentY) + " != " + std::to_string(globalExtentY));
            }

            auto const gatherAlongY
                = [&](HostRowSums& planeValues, HostRowSums& globalValues)
            {
                REQUIRE_MPI_SUCCESS(MPI_Gatherv(
                    planeValues.data(),
                    domainExtentY,
                    MPI_DOUBLE,
                    globalValues.data(),
                    y_extents.data(),
                    y_origins.data(),
                    MPI_DOUBLE,
                    0,
                    m_plane.comm));
            };
            gatherAlongY(reducedMomSq, globalMomSq);
            gatherAlongY(reducedPosSq, globalPosSq);
            gatherAlongY(reducedMomPosProd, globalMomPosProd);
            gatherAlongY(reducedElectronCount, globalElectronCount);

            if(emitOnThisRank)
            {
                using dbl = std::numeric_limits<scalar_64>;
                dumpFile.precision(dbl::digits10);
                if(currentStep > 0.0)
                {
                    int windowStart_y = windowRef.globalDimensions.offset.y();
                    int windowStop_y = windowRef.globalDimensions.size.y() + windowStart_y;
                    if(isFirstStep == true)
                    {
                        dumpFile << "#step totalSpread" << std::scientific;
                        for(int i = windowStart_y; i < (windowStop_y + 10); i += 10)
                        {
                            dumpFile << " " << i * sim.si.getCellExtent().y();
                        }
                        dumpFile << std::endl;
                        isFirstStep = false;
                    }
                    dumpFile << currentStep << " " << std::scientific;

                    long double electronCount_all = 0.0;
                    long double uxSq_all = 0.0;
                    long double posSq_SI_all = 0.0;
                    long double momPosProd_all = 0.0;

                    auto const leptonMassSq = sim.si.getLeptonMass() * sim.si.getLeptonMass();
                    for(int i = windowStart_y; i < windowStop_y; i++)
                    {
                        electronCount_all += static_cast<long double>(globalElectronCount.data()[i]);
                        uxSq_all += static_cast<long double>(globalMomSq.data()[i]) * sim.unit.mass()
                                   * sim.unit.mass() / leptonMassSq;
                        posSq_SI_all += static_cast<long double>(globalPosSq.data()[i]) * sim.unit.length()
                                       * sim.unit.length();
                        momPosProd_all += static_cast<long double>(globalMomPosProd.data()[i]) * sim.unit.mass()
                                   * sim.unit.length() / sim.si.getLeptonMass();
                    }
                    scalar_64 totalSpread = math::sqrt(
                                            static_cast<scalar_64>(posSq_SI_all) * static_cast<scalar_64>(uxSq_all)
                                            - static_cast<scalar_64>(momPosProd_all) * static_cast<scalar_64>(momPosProd_all))
                                        / static_cast<scalar_64>(electronCount_all);

                    if(totalSpread > 0.0)
                    {
                        dumpFile << totalSpread << " ";
                    }
                    else
                    {
                        dumpFile << "0.0 ";
                    }

                    auto const momSqNorm
                        = sim.unit.speed() * sim.unit.speed() * sim.si.getLeptonMass() * sim.si.getLeptonMass();
                    auto const momPosNorm = sim.unit.speed() * sim.si.getLeptonMass();
                    for(int i = windowStart_y; i < windowStop_y; i += 10)
                    {
                        scalar_64 electronCount = globalElectronCount.data()[i];
                        scalar_64 momSq_SI = globalMomSq.data()[i] * sim.unit.mass() * sim.unit.speed()
                                           * sim.unit.mass() * sim.unit.speed();
                        scalar_64 posSq_SI = globalPosSq.data()[i] * sim.unit.length() * sim.unit.length();
                        scalar_64 momPosProd_SI
                            = globalMomPosProd.data()[i] * sim.unit.mass() * sim.unit.speed() * sim.unit.length();
                        for(int j = i + 1; j < i + 10 && j < windowStop_y; j++)
                        {
                            electronCount += globalElectronCount.data()[j];
                            momSq_SI += globalMomSq.data()[j] * sim.unit.mass() * sim.unit.speed() * sim.unit.mass()
                                       * sim.unit.speed();
                            posSq_SI += globalPosSq.data()[j] * sim.unit.length() * sim.unit.length();
                            momPosProd_SI
                                += globalMomPosProd.data()[j] * sim.unit.mass() * sim.unit.speed() * sim.unit.length();
                        }
                        scalar_64 ux2 = momSq_SI / momSqNorm;
                        scalar_64 xux = momPosProd_SI / momPosNorm;
                        scalar_64 emit = math::sqrt((posSq_SI * ux2 - xux * xux)) / electronCount;
                        if(electronCount < std::numeric_limits<scalar_64>::epsilon())
                        {
                            dumpFile << "0.0 ";
                        }
                        else if(emit > 0.0 && emit < std::numeric_limits<scalar_64>::max())
                        {
                            dumpFile << emit << " ";
                        }
                        else
                        {
                            dumpFile << "-0.0 ";
                        }
                    }
                    dumpFile << std::endl;
                }
            }
        }

        std::unique_ptr<RowSums> gMomSq;

        std::unique_ptr<RowSums> gPosSq;

        std::unique_ptr<RowSums> gMomPosProd;

        std::unique_ptr<RowSums> gElectronCount;

        TilingDesc* m_cellLayout = nullptr;

        std::string filename;

        std::ofstream dumpFile;

        bool emitOnThisRank = false;
        bool isFirstStep = true;

        struct TransversePlane
        {
            std::unique_ptr<acclib::mpi::MPISubgroupReducer> reducer;
            bool isLeader = false;
            MPI_Comm comm = MPI_COMM_NULL;
        };
        TransversePlane m_plane;

        std::shared_ptr<Help> m_helpHandle;
        size_t m_instanceId;
    };

    namespace particles
    {
        namespace traits
        {
            template<typename T_ParticleGroup, typename T_AnySpecies>
            struct SpeciesSuitableForSolver<T_ParticleGroup, CalcTransverseMoments<T_AnySpecies>>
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

CODE_REGISTER_SPECIES_PLUGIN(plasmasim::plugins::multi::Master<plasmasim::CalcTransverseMoments<boost::mpl::_1>>);
