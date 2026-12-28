
#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "ParticleDetector_kernel.hpp"

#    include "ParticleDetectorFunctors.hpp"
#    include "plasmasim/particles/boundary/Utility.hpp"
#    include "plasmasim/particles/filter/filter.hpp"
#    include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#    include "plasmasim/plugins/PluginCatalog.hpp"
#    include "plasmasim/plugins/common/particleMeshDataAttributes.hpp"
#    include "plasmasim/plugins/common/particleMeshDataFileSuffix.hpp"
#    include "plasmasim/plugins/common/particleMeshDataMetaWriter.hpp"
#    include "plasmasim/plugins/misc/misc.hpp"
#    include "plasmasim/plugins/multi/multi.hpp"

#    include <acclib/algorithms/math.hpp>
#    include <acclib/dataHandling/DatasetRegistry.hpp>
#    include <acclib/workerTeam/workerTeam.hpp>
#    include <acclib/mappings/kernel/AreaTiling.hpp>
#    include <acclib/mappings/simulation/Filesystem.hpp>
#    include <acclib/math/Vector.hpp>
#    include <acclib/mpi/MPISubgroupReducer.hpp>
#    include <acclib/mpi/reductionStrategies/Reduce.hpp>
#    include <acclib/particles/HandlingPolicies.hpp>
#    include <acclib/traits/FlagPresence.hpp>
#    include <acclib/traits/CarriesIdentifiers.hpp>

#    include <boost/filesystem.hpp>

#    include <cstdlib>
#    include <fstream>
#    include <iostream>
#    include <memory>
#    include <string>
#    include <vector>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    using namespace acclib;

    namespace po = boost::program_options;

    template<class SpeciesStorageType>
    class AngleBinnedDetector : public plugins::multi::IVariant
    {
        using DeviceDetectorBuffer = acclib::DeviceStore<scalar_X, AXES3>;
        using HostDetectorBuffer = acclib::HostStore<scalar_X, AXES3>;

    public:
        using MyDetectorFunctor = DetectorFunctor<typename DeviceDetectorBuffer::FieldViewType>;

    private:
        std::shared_ptr<MyDetectorFunctor> detectorFunctor;

        std::unique_ptr<acclib::mpi::MPISubgroupReducer> detectorReduce;

        template<typename T>
        std::vector<T> dropEnergyDimension(std::vector<T> vector)
        {
            if(this->energyBinCount == 1)
            {
                vector.erase(vector.begin());
            }
            return vector;
        };

        void metaWriters(::openPMD::Series& series, ::openPMD::Mesh& mesh, uint32_t currentStep)
        {
            mesh.setAttribute<scalar_X>("pitchLimit[deg]", halfPitchSpan_deg);
            mesh.setAttribute<scalar_X>("yawLimit[deg]", halfYawSpan_deg);
            mesh.setAttribute<scalar_64>("centerPitch[deg]", centerPitch_deg);
            mesh.setAttribute<scalar_64>("centerYaw[deg]", centerYaw_deg);

            openPMD::MetaAttributeWriter metaWriters;
            metaWriters(
                series,
                series.iterations[currentStep],
                currentStep,
                  false,
                  false,
                  false);
            openPMD::MeshAttributeSetter meshAttributeSetter(currentStep);

            if(this->energyBinCount > 1)
            {
                scalar_64 const lowerEnergyBound_SI = this->photonEnergyThreshold * sim.unit.energyScale();
                scalar_64 const upperEnergyBound_SI = this->upperEnergyBound * sim.unit.energyScale();
                scalar_64 const lowerEnergy_keV = 1.0e-3 * sim.si.conv().jouleToElectronVolt(lowerEnergyBound_SI);
                scalar_64 const upperEnergy_keV = 1.0e-3 * sim.si.conv().jouleToElectronVolt(upperEnergyBound_SI);

                mesh.setAttribute<scalar_64>("photonEnergyThreshold[keV]", lowerEnergy_keV);
                mesh.setAttribute<scalar_64>("upperEnergyBound[keV]", upperEnergy_keV);
                mesh.setAttribute<bool>("useLogEnergyBins", this->useLogEnergyBins);

                meshAttributeSetter.m_axisNames = {"energyScale bin", "centerPitch", "centerYaw"};
                meshAttributeSetter.m_globalGridOffset = {lowerEnergy_keV, centerPitch_deg, centerYaw_deg};
                meshAttributeSetter.m_cellSpacing
                    = {
                       this->useLogEnergyBins ? 0 : scalar_X(upperEnergy_keV - lowerEnergy_keV) / this->energyBinCount,
                       scalar_X(halfPitchSpan_deg - centerPitch_deg) / mesh.getExtent()[1],
                       scalar_X(halfYawSpan_deg - centerYaw_deg) / mesh.getExtent()[2]};
            }
            else
            {
                meshAttributeSetter.m_axisNames = {"centerPitch", "centerYaw"};
                meshAttributeSetter.m_globalGridOffset = {centerPitch_deg, centerYaw_deg};
                meshAttributeSetter.m_cellSpacing
                    = {scalar_X(halfPitchSpan_deg - centerPitch_deg) / mesh.getExtent()[1],
                       scalar_X(halfYawSpan_deg - centerYaw_deg) / mesh.getExtent()[2]};
            }
            constexpr scalar_64 unitSI = sim.unit.nominalNumParticlesPerMacroParticle() * sim.unit.energyScale();
            meshAttributeSetter.m_unitScaleSI = unitSI;
            meshAttributeSetter.m_unitExponents
                = {{::openPMD::UnitDimension::M, 1},
                   {::openPMD::UnitDimension::L, 2},
                   {::openPMD::UnitDimension::T, -2}};
            meshAttributeSetter.m_lengthUnitSI = 1;

            meshAttributeSetter(mesh);
        }

    public:
        void restart(uint32_t restartIteration, std::string const& resumeFolder) override
        {
            HostDetectorBuffer hostLeftPartsBuffer(this->deviceLeftPartsBuffer->maxExtentND());

            acclib::DomainDecomposer<spatialDims>& partitionCtrl = acclib::Environment<spatialDims>::get().DomainDecomposer();
            acclib::CartesianCommunicator<spatialDims>& comm = partitionCtrl.getCommLink();
            uint32_t rank = comm.getMpiRank();

            if(rank == 0)
            {
                std::stringstream filename;
                filename << resumeFolder << "/" << this->outputFolderName << "/" << fileStem << "_%T."
                         << file_extension;

                ::openPMD::Series series(filename.str(), ::openPMD::Access::READ_ONLY);

                auto dataset = series.iterations[restartIteration].meshes[this->leftPartsMeshName];

                ::openPMD::Extent extent = dataset.getExtent();
                ::openPMD::Offset offset(extent.size(), 0);
                dataset.loadChunk(
                    std::shared_ptr<scalar_X>{hostLeftPartsBuffer.data(), [](auto const*) {}},
                    offset,
                    extent);

                series.iterations[restartIteration].close();

                uint32_t reduceGroupSize = partitionCtrl.getWorldSize();

                auto* attributeStartPtr = hostLeftPartsBuffer.data();
                for(size_t i = 0u; i < hostLeftPartsBuffer.size(); ++i)
                    attributeStartPtr[i] /= scalar_X(reduceGroupSize);
            }

            eventHub::currentTransactionEvent().awaitTaskDone();
            REQUIRE_MPI_SUCCESS(MPI_Bcast(
                hostLeftPartsBuffer.data(),
                hostLeftPartsBuffer.size() * sizeof(scalar_X),
                MPI_CHAR,
                0,
                comm.getCartComm()));

            this->deviceLeftPartsBuffer->uploadFrom(hostLeftPartsBuffer);
        }

        void checkpoint(uint32_t currentStep, std::string const& checkpointFolder) override
        {
            DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();
            if(gc.getRankInWorld() == 0)
            {
                acclib::Filesystem::get().makeSharedDirectory(checkpointFolder + "/" + this->outputFolderName);
            }
            auto dataSize = this->deviceLeftPartsBuffer->maxExtentND();
            HostDetectorBuffer hostLeftPartsBuffer(dataSize);
            HostDetectorBuffer hostTotalBuffer(dataSize);

            hostLeftPartsBuffer.uploadFrom(*this->deviceLeftPartsBuffer);


            (*detectorReduce)(
                acclib::math::operation::Add(),
                hostTotalBuffer.data(),
                hostLeftPartsBuffer.data(),
                hostTotalBuffer.size(),
                mpi::reductionStrategies::Reduce());

            if(!this->detectorReduce->isResultReady(mpi::reductionStrategies::Reduce()))
                return;

            std::stringstream filename;
            filename << checkpointFolder << "/" << this->outputFolderName << "/" << fileStem << "_%T."
                     << file_extension;
            ::openPMD::Series series(filename.str(), ::openPMD::Access::CREATE);

            auto dataSizeUint64 = precisionConvert<size_t>(dataSize);
            auto windowOriginInBuffer = dropEnergyDimension(::openPMD::Extent{0, 0, 0});
            auto bufferExtent
                = dropEnergyDimension(::openPMD::Extent{dataSizeUint64.z(), dataSizeUint64.y(), dataSizeUint64.x()});

            auto iteration = series.iterations[currentStep];
            auto mesh = iteration.meshes[this->leftPartsMeshName];

            mesh.resetDataset({::openPMD::determineDatatype<scalar_X>(), bufferExtent});
            mesh.storeChunk(
                std::shared_ptr<scalar_X>{hostTotalBuffer.data(), [](auto const*) {}},
                windowOriginInBuffer,
                bufferExtent);
            metaWriters(series, mesh, currentStep);
            iteration.close();
        }

    private:
        void configureDetector()
        {
            namespace pm = acclib::math;

            auto const rejectOption = [this](std::string const& problem)
            {
                std::stringstream msg;
                msg << "[ExtensionType] [" << m_helpHandle->readOptionPrefix() << "] " << problem << std::endl;
                throw std::runtime_error(msg.str());
            };

            if(!(this->yawAperture_deg > scalar_X(0.0) && this->yawAperture_deg <= scalar_X(360.0)))
                rejectOption("yawAperture has to be within (0, 360].");
            if(!(this->pitchAperture_deg > scalar_X(0.0) && this->pitchAperture_deg <= scalar_X(180.0)))
                rejectOption("pitchAperture has to be within (0, 180].");
            if(this->photonEnergyThreshold < scalar_X(0.0))
                rejectOption("photonEnergyThreshold can not be negative.");
            if(this->useLogEnergyBins && this->photonEnergyThreshold == scalar_X(0.0))
                rejectOption("photonEnergyThreshold can not be zero in logarithmic scaling.");
            if(this->energyBinCount > 1 && this->upperEnergyBound <= this->photonEnergyThreshold)
                rejectOption("photonEnergyThreshold has to be less than upperEnergyBound.");

            this->halfYawSpan_deg = scalar_X(0.5) * this->yawAperture_deg;
            this->halfPitchSpan_deg = scalar_X(0.5) * this->pitchAperture_deg;
            scalar_64 const lowerEnergyBound_SI = sim.si.conv().electronVoltToJoule(this->photonEnergyThreshold * 1.0e3);
            scalar_64 const upperEnergyBound_SI = sim.si.conv().electronVoltToJoule(this->upperEnergyBound * 1.0e3);
            this->photonEnergyThreshold = lowerEnergyBound_SI / sim.unit.energyScale();
            this->upperEnergyBound = upperEnergyBound_SI / sim.unit.energyScale();

            auto binGridSize = NdVector<AXES3>(this->yawBinCount, this->pitchBinCount, this->energyBinCount);
            this->deviceDetectorBuffer = std::make_unique<DeviceDetectorBuffer>(binGridSize);
            this->deviceLeftPartsBuffer = std::make_unique<DeviceDetectorBuffer>(binGridSize);
            this->hostDetectorBuffer = std::make_unique<HostDetectorBuffer>(binGridSize);
            this->hostTotalDetectorBuffer = std::make_unique<HostDetectorBuffer>(binGridSize);

            this->deviceLeftPartsBuffer->setValue(scalar_X(0.0));

            this->detectorReduce = std::make_unique<acclib::mpi::MPISubgroupReducer>();
            this->detectorReduce->participate(true);

            constexpr scalar_64 radiansPerDegree = acclib::math::Pi<scalar_64>::value / scalar_64(180.0);
            scalar_64 const centerYaw_rad = this->centerYaw_deg * radiansPerDegree;
            scalar_64 const centerPitch_rad = this->centerPitch_deg * radiansPerDegree;
            this->calorimeterPageBasisY = vec3_X(
                math::sin(centerYaw_rad) * math::cos(centerPitch_rad),
                math::cos(centerYaw_rad) * math::cos(centerPitch_rad),
                math::sin(centerPitch_rad));
            if(math::abs(this->calorimeterPageBasisY.z()) == scalar_X(1.0))
            {
                this->calorimeterPageBasisX = vec3_X(1.0, 0.0, 0.0);
            }
            else
            {
                vec3_X const minusZAxis(0.0, 0.0, -1.0);
                this->calorimeterPageBasisX = acclib::math::cross(minusZAxis, this->calorimeterPageBasisY);
                this->calorimeterPageBasisX /= acclib::math::euclideanNorm(this->calorimeterPageBasisX);
            }
            this->calorimeterPageBasisZ = acclib::math::cross(this->calorimeterPageBasisX, this->calorimeterPageBasisY);

            DetectorBinning binning;
            binning.yawLimit = this->halfYawSpan_deg * radiansPerDegree;
            binning.pitchLimit = this->halfPitchSpan_deg * radiansPerDegree;
            binning.yawBinCount = this->yawBinCount;
            binning.pitchBinCount = this->pitchBinCount;
            binning.energyBinCount = this->energyBinCount;
            binning.photonEnergyThreshold
                = this->useLogEnergyBins ? acclib::math::log10(this->photonEnergyThreshold) : this->photonEnergyThreshold;
            binning.upperEnergyBound
                = this->useLogEnergyBins ? acclib::math::log10(this->upperEnergyBound) : this->upperEnergyBound;
            binning.useLogEnergyBins = this->useLogEnergyBins;
            CalorimeterPageBasis const pageBasis{
                this->calorimeterPageBasisX,
                this->calorimeterPageBasisY,
                this->calorimeterPageBasisZ};
            this->detectorFunctor = std::make_shared<MyDetectorFunctor>(binning, pageBasis);

            bool const isReduceRoot = this->detectorReduce->isResultReady(mpi::reductionStrategies::Reduce());
            if(isReduceRoot)
            {
                acclib::Filesystem::get().makeSharedDirectory(this->outputFolderName);
            }

            Environment<>::get().ModuleConnector().setTriggerPeriod(this, m_helpHandle->triggerInterval.get(m_instanceId));
        }

        void writeDetectorFile(uint32_t currentStep)
        {
            std::stringstream filename;
            filename << this->outputFolderName << "/" << fileStem << "_%T." << file_extension;
            ::openPMD::Series series(filename.str(), ::openPMD::Access::CREATE);

            auto offset = dropEnergyDimension(::openPMD::Offset{0, 0, 0});

            auto bufferSizeND = this->hostTotalDetectorBuffer->totalExtentND();
            auto dataSizeUint64 = precisionConvert<size_t>(bufferSizeND);
            auto extent = dropEnergyDimension(::openPMD::Extent{dataSizeUint64.z(), dataSizeUint64.y(), dataSizeUint64.x()});

            auto detectorMesh = series.iterations[currentStep].meshes["detectorMesh"];
            detectorMesh.resetDataset({::openPMD::determineDatatype<scalar_X>(), extent});
            detectorMesh.storeChunk(
                std::shared_ptr<scalar_X>{this->hostTotalDetectorBuffer->data(), [](auto const*) {}},
                std::move(offset),
                std::move(extent));

            metaWriters(series, detectorMesh, currentStep);

            series.iterations[currentStep].close();
        }

    public:
        struct Help : public plugins::multi::IVariantFactory
        {
            std::shared_ptr<IVariant> create(
                std::shared_ptr<IVariantFactory>& help,
                size_t const id,
                TilingDesc* cellSetup) override
            {
                return std::make_shared<AngleBinnedDetector<SpeciesStorageType>>(help, id, cellSetup);
            }

            template<typename T>
            using Op = typename particles::traits::GenerateSolversIfSpeciesSuitable<T, SpeciesStorageType>::type;
            using SuitableFilters = acclib::mp_flatten<acclib::mp_transform<Op, particles::filter::ParticleFilterSet>>;

            plugins::multi::Option<std::string> triggerInterval = {"period", "enable plugin [for each n-th step]"};
            plugins::multi::Option<std::string> fileName = {"file", "output filename (prefix)"};
            plugins::multi::Option<std::string> filter = {"filter", "particle filter: "};
            plugins::multi::Option<std::string> extension
                = {"ext", "openPMD filename extension", openPMD::selectFileSuffix().c_str()};
            plugins::multi::Option<uint32_t> yawBinCount = {"yawBinCount", "number of bins for angle yaw.", 64};
            plugins::multi::Option<uint32_t> pitchBinCount = {"pitchBinCount", "number of bins for angle pitch.", 64};
            plugins::multi::Option<uint32_t> energyBinCount
                = {"energyBinCount", "number of bins for the energyScale spectrum. Disabled by default.", 1};
            plugins::multi::Option<scalar_X> photonEnergyThreshold = {"photonEnergyThreshold", "minimal detectable energyScale in keV.", 0.0};
            plugins::multi::Option<scalar_X> upperEnergyBound = {"upperEnergyBound", "maximal detectable energyScale in keV.", 1.0e3};
            plugins::multi::Option<uint32_t> useLogEnergyBins = {"useLogEnergyBins", "enable logarithmic energyScale scale.", 0};
            plugins::multi::Option<scalar_X> yawAperture
                = {"yawAperture", "opening angle yaw in degrees. 0 <= x <= 360.", 360.0};
            plugins::multi::Option<scalar_X> pitchAperture
                = {"pitchAperture", "opening angle pitch in degrees. 0 <= x <= 180.", 180.0};
            plugins::multi::Option<scalar_64> centerYaw
                = {"centerYaw", "yaw coordinate of detectorMesh position in degrees. Defaults to +y direction.", 0.0};
            plugins::multi::Option<scalar_64> centerPitch
                = {"centerPitch", "pitch coordinate of detectorMesh position in degrees. Defaults to +y direction.", 0.0};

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
                fileName.declareOptions(desc, parentPrefix + prefix);
                extension.declareOptions(desc, parentPrefix + prefix);
                filter.declareOptions(desc, parentPrefix + prefix, std::string("[") + joinedFilterLabels + "]");
                yawBinCount.declareOptions(desc, parentPrefix + prefix);
                pitchBinCount.declareOptions(desc, parentPrefix + prefix);
                energyBinCount.declareOptions(desc, parentPrefix + prefix);
                photonEnergyThreshold.declareOptions(desc, parentPrefix + prefix);
                upperEnergyBound.declareOptions(desc, parentPrefix + prefix);
                useLogEnergyBins.declareOptions(desc, parentPrefix + prefix);
                yawAperture.declareOptions(desc, parentPrefix + prefix);
                pitchAperture.declareOptions(desc, parentPrefix + prefix);
                centerYaw.declareOptions(desc, parentPrefix + prefix);
                centerPitch.declareOptions(desc, parentPrefix + prefix);
            }

            void expandOptions(
                boost::program_options::options_description& desc,
                std::string const& parentPrefix = std::string{}) override
            {
            }

            void checkOptionValues() override
            {
                if(triggerInterval.size() != fileName.size())
                    throw std::runtime_error(
                        name + ": parameter file and period are not used the same number of times");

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

            std::string const name = "AngleBinnedDetector";
            std::string const description = "(virtually) propagates and collects particles to infinite distance";
            std::string const prefix = SpeciesStorageType::PageType::getName() + std::string("_calorimeter");
        };

        static std::shared_ptr<plugins::multi::IVariantFactory> buildHelp()
        {
            return std::shared_ptr<plugins::multi::IVariantFactory>(new Help{});
        }

        AngleBinnedDetector(
            std::shared_ptr<plugins::multi::IVariantFactory>& help,
            size_t const id,
            TilingDesc* cellSetup)
            : m_helpHandle(std::static_pointer_cast<Help>(help))
            , m_instanceId(id)
            , m_cellLayout(cellSetup)
            , leftPartsMeshName("calorimeterLeftParticles")
        {
            outputFolderName = m_helpHandle->readOptionPrefix() + "/";
            fileStem = m_helpHandle->readOptionPrefix() + "_" + m_helpHandle->filter.get(m_instanceId);
            file_extension = m_helpHandle->extension.get(m_instanceId);
            yawBinCount = m_helpHandle->yawBinCount.get(m_instanceId);
            pitchBinCount = m_helpHandle->pitchBinCount.get(m_instanceId);
            energyBinCount = m_helpHandle->energyBinCount.get(m_instanceId);
            photonEnergyThreshold = m_helpHandle->photonEnergyThreshold.get(m_instanceId);
            upperEnergyBound = m_helpHandle->upperEnergyBound.get(m_instanceId);
            useLogEnergyBins = m_helpHandle->useLogEnergyBins.get(m_instanceId);
            yawAperture_deg = m_helpHandle->yawAperture.get(m_instanceId);
            pitchAperture_deg = m_helpHandle->pitchAperture.get(m_instanceId);
            centerYaw_deg = m_helpHandle->centerYaw.get(m_instanceId);
            centerPitch_deg = m_helpHandle->centerPitch.get(m_instanceId);
            triggerInterval = m_helpHandle->triggerInterval.get(m_instanceId);

            configureDetector();
        }

        void notify(uint32_t currentStep) override
        {
            this->deviceDetectorBuffer->uploadFrom(*this->deviceLeftPartsBuffer);

            this->detectorFunctor->setDetectorData(this->deviceDetectorBuffer->getAccessor());

            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            auto particles = dc.get<SpeciesStorageType>(SpeciesStorageType::PageType::getName());

            auto const tiler = makeAreaTiler<INNER + OUTER>(*this->m_cellLayout);
            auto const grid = tiler.launchGridExtent();

            GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
            auto beginInnerCellsLocal = acclib::NdVector<spatialDims>::create(0);
            auto endInnerCellsLocal = beginInnerCellsLocal + gridPartition.getLocalRegion().size;


            auto kernel = ACCLIB_LOCKSTEP_KERNEL(KernelParticleDetector{}).config(grid, *particles);
            auto calorimeterLaunch = std::bind(
                kernel,
                particles->getDevicePtclBox(),
                *this->detectorFunctor,
                tiler,
                beginInnerCellsLocal,
                endInnerCellsLocal,
                std::placeholders::_1);

            auto globalIdSource = dc.get<IdAllocator>("nextJobId");

            meta::IndexSweep<typename Help::SuitableFilters, plugins::misc::RunIfFilterMatches<boost::mpl::_1>>{}(
                m_helpHandle->filter.get(m_instanceId),
                currentStep,
                globalIdSource->getDeviceCounter(),
                calorimeterLaunch);

            this->hostDetectorBuffer->uploadFrom(*this->deviceDetectorBuffer);

            (*detectorReduce)(
                acclib::math::operation::Add(),
                this->hostTotalDetectorBuffer->data(),
                this->hostDetectorBuffer->data(),
                this->hostDetectorBuffer->size(),
                mpi::reductionStrategies::Reduce());

            if(!this->detectorReduce->isResultReady(mpi::reductionStrategies::Reduce()))
                return;

            this->writeDetectorFile(currentStep);
        }

        void onParticleExit(std::string const& leavingSpecies, int32_t direction) override
        {
            if(this->triggerInterval.empty())
                return;
            if(leavingSpecies != SpeciesStorageType::PageType::getName())
                return;

            this->detectorFunctor->setDetectorData(this->deviceLeftPartsBuffer->getAccessor());

            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            auto particles = dc.get<SpeciesStorageType>(leavingSpecies);

            auto tilerFactory = particles::boundary::getTilerFactory(*particles, direction);
            auto const tiler = tilerFactory(*this->m_cellLayout);
            auto grid = tiler.launchGridExtent();

            acclib::NdVector<spatialDims> beginOuterCellsTotal, endOuterCellsTotal;
            particles::boundary::queryGhostBounds(
                *particles,
                direction,
                beginOuterCellsTotal,
                endOuterCellsTotal);
            GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
            acclib::NdVector<spatialDims> totalToLocalShift
                = gridPartition.getGlobalRegion().offset + gridPartition.getLocalRegion().offset;
            auto const beginOuterCellsLocal = beginOuterCellsTotal - totalToLocalShift;
            auto const endOuterCellsLocal = endOuterCellsTotal - totalToLocalShift;


            auto kernel = ACCLIB_LOCKSTEP_KERNEL(KernelParticleDetector{}).config(grid, *particles);
            auto calorimeterLaunch = std::bind(
                kernel,
                particles->getDevicePtclBox(),
                (MyDetectorFunctor) * this->detectorFunctor,
                tiler,
                beginOuterCellsLocal,
                endOuterCellsLocal,
                std::placeholders::_1);

            auto globalIdSource = dc.get<IdAllocator>("nextJobId");

            meta::IndexSweep<typename Help::SuitableFilters, plugins::misc::RunIfFilterMatches<boost::mpl::_1>>{}(
                m_helpHandle->filter.get(m_instanceId),
                Environment<>::get().RunDescription().getStepIndex(),
                globalIdSource->getDeviceCounter(),
                calorimeterLaunch);
        }

    private:
        std::shared_ptr<Help> m_helpHandle;
        size_t m_instanceId;
        std::string outputFolderName;
        std::string fileStem;
        std::string file_extension;
        TilingDesc* m_cellLayout;
        std::ofstream dumpFile;
        std::string const leftPartsMeshName;
        std::string triggerInterval;

        uint32_t yawBinCount;
        uint32_t pitchBinCount;
        uint32_t energyBinCount;
        scalar_X photonEnergyThreshold;
        scalar_X upperEnergyBound;
        bool useLogEnergyBins;
        scalar_X yawAperture_deg;
        scalar_X pitchAperture_deg;
        scalar_X halfYawSpan_deg;
        scalar_X halfPitchSpan_deg;

        scalar_64 centerYaw_deg;
        scalar_64 centerPitch_deg;

        vec3_X calorimeterPageBasisX;
        vec3_X calorimeterPageBasisY;
        vec3_X calorimeterPageBasisZ;

        std::unique_ptr<DeviceDetectorBuffer> deviceDetectorBuffer;
        std::unique_ptr<DeviceDetectorBuffer> deviceLeftPartsBuffer;
        std::unique_ptr<HostDetectorBuffer> hostDetectorBuffer;
        std::unique_ptr<HostDetectorBuffer> hostTotalDetectorBuffer;
    };

    namespace particles
    {
        namespace traits
        {
            template<typename T_ParticleGroup, typename T_AnySpecies>
            struct SpeciesSuitableForSolver<T_ParticleGroup, AngleBinnedDetector<T_AnySpecies>>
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

CODE_REGISTER_SPECIES_PLUGIN(plasmasim::plugins::multi::Master<plasmasim::AngleBinnedDetector<boost::mpl::_1>>);
#endif
