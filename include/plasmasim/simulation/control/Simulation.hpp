
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/MagneticField.hpp"
#include "plasmasim/fields/ElectricField.hpp"
#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/fields/FieldScratch.hpp"
#include "plasmasim/fields/EmFieldSolver/SolverList.hpp"
#include "plasmasim/fields/sponge/AbsorberBase.hpp"
#include "plasmasim/fields/sponge/pml/Field.hpp"
#include "plasmasim/initialization/StartupController.hpp"
#include "plasmasim/initialization/GridDistributionParser.hpp"
#include "plasmasim/particles/SpeciesLifecycle.hpp"
#include "plasmasim/particles/debyeScreening/Check.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/manipulators/manipulators.hpp"
#include "plasmasim/random/seed/ISeedSource.hpp"
#include "plasmasim/simulation/control/GridSizeCorrector.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"
#include "plasmasim/simulation/control/checkpointMode.hpp"
#include "plasmasim/simulation/stage/PairScatter.hpp"
#include "plasmasim/simulation/stage/BackgroundCurrentStage.hpp"
#include "plasmasim/simulation/stage/ParticleDepositStage.hpp"
#include "plasmasim/simulation/stage/CurrentToFieldAdder.hpp"
#include "plasmasim/simulation/stage/CurrentZeroing.hpp"
#include "plasmasim/simulation/stage/FieldDampingStage.hpp"
#include "plasmasim/simulation/stage/AmbientFieldStage.hpp"
#include "plasmasim/simulation/stage/StepBegin.hpp"
#include "plasmasim/simulation/stage/MomentumSnapshot.hpp"
#include "plasmasim/simulation/stage/ParticleEdgeOptions.hpp"
#include "plasmasim/simulation/stage/ParticleSeeding.hpp"
#include "plasmasim/simulation/stage/IonizationStage.hpp"
#include "plasmasim/simulation/stage/ParticleAdvance.hpp"
#include "plasmasim/simulation/stage/RuntimeFilePath.hpp"
#include "plasmasim/simulation/stage/SynchrotronEmission.hpp"
#include "plasmasim/versionReport.hpp"

#include <acclib/assert.hpp>
#include <acclib/dimensions/ExtentLayout.hpp>
#include <acclib/mappings/kernel/TilingDescription.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/mappings/simulation/GridPartition.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/meta/conversion/ListToTable.hpp>
#include <acclib/particles/memory/buffers/HeapMirrorBuffer.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>
#include <acclib/particles/traits/SpeciesByIdentifier.hpp>
#include <acclib/random/PrngProvider.hpp>
#include <acclib/random/methods/methods.hpp>
#include <acclib/runControl/CheckpointControl.hpp>
#include <acclib/runControl/SimulationDriver.hpp>
#include <acclib/types.hpp>
#include <acclib/verify.hpp>

#include <boost/lexical_cast.hpp>
#include <boost/mpl/placeholders.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <functional>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace plasmasim
{
    using namespace acclib;

    namespace particles
    {
        template<typename T_SpeciesArg>
        struct AllocateSpecies
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            using PageType = typename ResolvedSpecies::PageType;

            template<typename T_MemPool, typename T_CellGeometry>
            HOST_INLINE void operator()(std::shared_ptr<T_MemPool> const& memPool, T_CellGeometry* cellGeometry) const
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                dc.consume(std::make_unique<ResolvedSpecies>(memPool, *cellGeometry, PageType::getName()));
            }
        };

        template<typename T_SpeciesArg>
        struct ReportMemoryUsage
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            using PageType = typename ResolvedSpecies::PageType;

            template<typename T_MemPool>
            HOST_INLINE void operator()(std::shared_ptr<T_MemPool> const& memPool) const
            {
#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
                auto alpakaStream = acclib::eventHub::computeQueueFor(IJob::TASK_ACCELERATOR)->getBackendQueue();
                log<codeLog::ALLOCATION>("mallocMC: free slots for species %3%: %1% a %2%")
                    % memPool->getAvailableSlots(
                        manager::Device<AcceleratorDevice>::get().current(),
                        alpakaStream,
                        sizeof(PageType))
                    % sizeof(PageType) % PageType::getName();
#endif
            }
        };
    }

    using CheckpointedSimBase = SimulationDriver<spatialDims, runControl::CheckpointControl<checkpointAvailable>>;

    class Simulation : public CheckpointedSimBase
    {
    public:
        Simulation() = default;

        void pluginDeclareOptions(po::options_description& desc) override
        {
            CheckpointedSimBase::pluginDeclareOptions(desc);

            desc.add_options()(
                "versionOnce", po::value<bool>(&showVersionBanner)->zero_tokens(),
                "print version information once and start")
                ("no-start-simulation", po::bool_switch(&skipRun)->default_value(false), "Do not actually run the simulation but initialise everything, skip simulation and finalise.")
                ("devices,d", po::value<std::vector<uint32_t>>(&devices)->multitoken(),
                 "number of devices in each dimension")
                ("grid,g", po::value<std::vector<uint32_t>>(&gridSize)->multitoken(),
                 "size of the simulation grid")
                ("gridDist",  po::value<std::vector<std::string>>(&cellSplitPatterns)->multitoken(),
                 "Regex to describe the static distribution of the cells for each device,"
                 "default: equal distribution over all devices\n"
                 "  example:\n"
                 "    -d 2 4 1\n"
                 "    -g 128 192 12\n"
                 "    --gridDist \"64{2}\" \"64,32{2},64\"\n")
                ("periodicFlags", po::value<std::vector<uint32_t>>(&periodicFlags)->multitoken(),
                 "specifying whether the grid is periodicFlags (1) or not (0) in each dimension, default: no "
                 "periodicFlags dimensions")
                ("moving,m", po::value<bool>(&windowMotion.enabled)->zero_tokens(),
                 "enable sliding/moving window")
                ("slideTriggerRatio", po::value<scalar_64>(&windowMotion.triggerRatio)->default_value(0.9),
                 "ratio of the global window size in y which defines when to start sliding the window. "
                 "The window starts sliding at the time required to pass the distance of"
                 "slideTriggerRatio * (global window size in y) when moving with the speed of light")
                ("stopWindow", po::value<int32_t>(&windowMotion.stopStep)->default_value(-1),
                 "stops the window at stimulation step, "
                 "-1 means that window is never stopping")
                ("autoResizeDomain", po::value<bool>(&autoResizeDomain)->default_value(true),
                 "auto adjust the grid size if PlasmaSim conditions are not fulfilled")
                ("ranksPerDevice,r", po::value<uint32_t>(&ranksPerDevice)->default_value(1u),
                 "set the number of MPI ranks using a single device together")
                ("apu", po::value<bool>(&sharedHostDeviceMemory)->zero_tokens(),
                     "enable APU mode where host and device share the same memory");

            emfCurrentCoupler
                = std::make_shared<simulation::stage::CurrentToFieldAdder>();
            emfCurrentCoupler->declareOptions(desc);
            boundaryDamper.declareOptions(desc);
            backgroundFieldStage = std::make_shared<simulation::stage::AmbientFieldStage>();
            backgroundFieldStage->declareOptions(desc);
            particleEdgeRules.declareOptions(desc);
            densityFileLoader.declareOptions(desc);
        }

        std::string pluginDisplayName() const override
        {
            return "PlasmaSim";
        }

        void pluginSetup() override
        {
            while(periodicFlags.size() < 3)
                periodicFlags.push_back(0);


            ACCLIB_VERIFY_MSG(
                devices.size() >= 2 && devices.size() <= 3,
                "Invalid number of devices.\nuse [-d dx=1 dy=1 dz=1]");

            while(devices.size() < 3)
                devices.push_back(1);

            if((spatialDims == 2) && (devices[2] > 1))
                std::cerr
                    << "Warning: " << devices[2] << " devices requested for z in a 2d simulation, this parameter "
                    << "will be reset to 1. Number of MPI ranks must be equal to the number of devices in x * y\n";


            ACCLIB_VERIFY_MSG(
                gridSize.size() >= 2 && gridSize.size() <= 3,
                "Invalid or missing grid size.\nuse -g width height [depth=1]");

            if(gridSize.size() == 2)
                gridSize.push_back(1);


            ACCLIB_VERIFY_MSG(
                !(windowMotion.enabled && devices[1] == 1),
                "Invalid configuration. Can't use moving window with one device in Y direction");

            NdVector<spatialDims> globalCellExtent;
            NdVector<spatialDims> gpus;
            NdVector<spatialDims> wrapsAxis;

            for(uint32_t i = 0; i < spatialDims; ++i)
            {
                globalCellExtent[i] = gridSize[i];
                gpus[i] = devices[i];
                wrapsAxis[i] = periodicFlags[i];
            }

            Environment<spatialDims>::get().bindDevices(gpus, wrapsAxis);
            acclib::DomainDecomposer<spatialDims>& gc = acclib::Environment<spatialDims>::get().DomainDecomposer();

            NdVector<spatialDims> localDevicePos(gc.getRankCoord());

            if(showVersionBanner && gc.getRankInWorld() == 0)
                void(collectSoftwareVersions(std::cout));

            ACCLIB_VERIFY_MSG(
                cellSplitPatterns.size() <= 3,
                "Too many grid distribution directions given. A maximum of three directions are supported.");

            std::size_t const splitAxisCount = std::min<std::size_t>(cellSplitPatterns.size(), spatialDims);
            for(uint32_t dim = 0; dim < splitAxisCount; ++dim)
            {
                GridDistributionParser gridDistParser(cellSplitPatterns.at(dim));

                gridDistParser.checkDeviceCount(gpus[dim]);

                gpuCellExtent[dim] = gridDistParser.cellsOnDevice(localDevicePos[dim]);
            }
            for(uint32_t dim = cellSplitPatterns.size(); dim < spatialDims; ++dim)
            {
                gpuCellExtent[dim] = globalCellExtent[dim] / gpus[dim];
            }

            boundaryDamper.load();

            NdVector<spatialDims> domainOrigin;

            GridSizeCorrector domainResizer(gpus, localDevicePos, wrapsAxis, windowMotion.enabled);

            if(!autoResizeDomain)
                domainResizer.setCheckOnly();

            domainResizer(globalCellExtent, gpuCellExtent, domainOrigin);

            Environment<spatialDims>::get().setupGridLayout(globalCellExtent, gpuCellExtent, domainOrigin);

            if(!windowMotion.enabled)
            {
                windowMotion.triggerRatio = 0.0;
                windowMotion.stopStep = 0;
            }
            WindowSlider::sharedInstance().setSlideTriggerPoint(windowMotion.triggerRatio);
            WindowSlider::sharedInstance().setStopSlideStep(windowMotion.stopStep);

            log<codeLog::DECOMPOSITION>("rank %1%; localsize %2%; localoffset %3%;") % localDevicePos.toString()
                % gpuCellExtent.toString() % domainOrigin.toString();

            CheckpointedSimBase::pluginSetup();

            ExtentLayout<spatialDims> layout(gpuCellExtent, GuardCellCount::toRuntimeVector() * TileCellSize::toRuntimeVector());
            cellSetup = std::make_unique<TilingDesc>(layout.totalExtentND(), NdVector<spatialDims>(GuardCellCount::toRuntimeVector()));

            if(gc.getRankInWorld() == 0)
            {
                if(WindowSlider::sharedInstance().isEnabled())
                    log<codeLog::MODEL_EVENTS>("Sliding DomainSlice is ON");
                else
                    log<codeLog::MODEL_EVENTS>("Sliding DomainSlice is OFF");
            }
        }

        void init() override
        {
            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

            dc.share(emfCurrentCoupler);

            emfCurrentCoupler->init();

            backgroundCurrentStage = std::make_shared<simulation::stage::BackgroundCurrentStage>(*cellSetup);
            dc.share(backgroundCurrentStage);

            radiationStage = std::make_shared<simulation::stage::SynchrotronEmission>(*cellSetup);

            registerFieldBuffers(dc);

            fieldSolverStage = std::make_shared<fields::FieldUpdater>(*cellSetup);
            dc.share(fieldSolverStage);

            dc.share(backgroundFieldStage);
            backgroundFieldStage->init(*cellSetup);

            particleEdgeRules.init();

            densityFileLoader.init();

            uint32_t const seedInput = random::seed::ISeedSource<random::SeedSource>{}();
            uint32_t const seed = std::hash<std::string>{}(std::to_string(seedInput));

            using RandomHandleFactory = acclib::random::PrngProvider<spatialDims, random::Generator>;
            auto numRandomStatesPerTile = NdVector<spatialDims>::create(1);
            numRandomStatesPerTile.x() = numPageSlots;
            auto rngStateCount = (Environment<spatialDims>::get().GridPartition().getLocalRegion().size / TileCellSize::toRuntimeVector())
                                * numRandomStatesPerTile;
            auto rngStateFactory = std::make_unique<RandomHandleFactory>(rngStateCount);
            if(Environment<spatialDims>::get().DomainDecomposer().getRankInWorld() == 0)
            {
                log<codeLog::MODEL_EVENTS>("used Random Number Generator: %1% seed: %2%") % rngStateFactory->getName() % seedInput;
            }

            acclib::DomainDecomposer<spatialDims>& partitionCtrl = acclib::Environment<spatialDims>::get().DomainDecomposer();
            rngStateFactory->init(partitionCtrl.getLinearRank() ^ seed);
            dc.consume(std::move(rngStateFactory));

#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
            auto heapQueue = acclib::eventHub::computeQueueFor(IJob::TASK_ACCELERATOR)->getBackendQueue();
            auto heapDevice = manager::Device<AcceleratorDevice>::get().current();
            memPool = std::make_shared<DeviceMemoryPool>(heapDevice, heapQueue, 0u);
            alpaka::wait(heapQueue);
#endif

            static_assert(
                acclib::isUnique<AllSpeciesList>,
                "AllSpeciesList contains multiple times the same species. Please check the file "
                "'speciedDefinition_param.hpp'.");
            meta::IndexSweep<AllSpeciesList, particles::AllocateSpecies<boost::mpl::_1>> allocateSpeciesStorage;
            allocateSpeciesStorage(memPool, cellSetup.get());

            size_t freeDeviceBytes = queryFreeDeviceBytes();
            if(freeDeviceBytes < reservedDeviceMemorySize)
            {
                acclib::log<codeLog::ALLOCATION>("%1% MiB free memory < %2% MiB required reserved memory")
                    % (freeDeviceBytes / 1024 / 1024) % (reservedDeviceMemorySize / 1024 / 1024);
                std::stringstream msg;
                msg << "Cannot reserve " << (reservedDeviceMemorySize / 1024 / 1024) << " MiB as there is only "
                    << (freeDeviceBytes / 1024 / 1024) << " MiB free device memory left";
                throw std::runtime_error(msg.str());
            }

#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
            size_t heapSize = freeDeviceBytes - reservedDeviceMemorySize;
            if(sharedHostDeviceMemory)
            {
                heapSize /= 2u;
                log<codeLog::ALLOCATION>("Shared RAM between GPU and host - using only half of the 'device' memory, remove "
                                    "'--apu' to use full device memory.");
            }
            else
                log<codeLog::ALLOCATION>(
                    "Device RAM is NOT shared between GPU and host, use '--apu' to signal shared device memory.");

            memPool->destructiveResize(heapDevice, heapQueue, heapSize);
            alpaka::wait(heapQueue);

            auto heapAllocBuffer = std::make_unique<HeapMirrorBuffer<DeviceMemoryPool>>(*memPool);
            dc.consume(std::move(heapAllocBuffer));

#endif

            meta::IndexSweep<AllSpeciesList, particles::ReportMemoryUsage<boost::mpl::_1>>
                reportSpeciesMemoryStats;
            reportSpeciesMemoryStats(memPool);

            logFreeDeviceMemory("free mem after all mem is allocated %1% MiB");

#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
            Environment<>::get().QueueRing().appendQueues(6);
#endif
        }

        uint32_t restoreOrInitStep() override
        {
            uint32_t step = 0;

            WindowSlider::sharedInstance().setSlidesDone(0, 0);
            DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();
            gc.applySlides(0);

            if(activeInitDriver)
            {
                activeInitDriver->reportSetup();
                if(this->checkpointer.prepareRestart(step))
                {
                    step = static_cast<uint32_t>(this->checkpointer.getResumeStep());
                    activeInitDriver->restart(step, this->checkpointer.getRestartPath());
                }
                else
                {
                    simulation::stage::ParticleSeeding{}(step);
                    particles::debyeScreening::check(*cellSetup);
                }
            }

            logFreeDeviceMemory("free mem after all particles are initialized %1% MiB");

            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            auto electricField = dc.get<ElectricField>(ElectricField::getName());
            auto magneticField = dc.get<MagneticField>(MagneticField::getName());

            JobTicket commEventE = electricField->asyncExchange(eventHub::currentTransactionEvent());
            eventHub::assignTransactionEvent(commEventE);
            JobTicket commEventB = magneticField->asyncExchange(eventHub::currentTransactionEvent());
            eventHub::assignTransactionEvent(commEventB);

            log<codeLog::RUN_STATE>("Starting simulation from timestep 0");
            return step;
        }

        void launchRun() override
        {
            if(!skipRun)
                CheckpointedSimBase::launchRun();
        }

        void advanceOneStep(uint32_t currentStep) override
        {
            using namespace simulation::stage;
            backgroundFieldStage->enable(currentStep);
            StepBegin{}(currentStep);
            MomentumSnapshot{}(currentStep);
            CurrentZeroing{}(currentStep);
            PairScatter{memPool}(*cellSetup, currentStep);
            IonizationStage{*cellSetup}(currentStep);
            (*radiationStage)(currentStep);
            JobTicket transferEvent;
            ParticleAdvance{}(currentStep, transferEvent);
            backgroundFieldStage->disable(currentStep);
            fieldSolverStage->update_preCurrent(currentStep);
            eventHub::assignTransactionEvent(transferEvent);
            (*backgroundCurrentStage)(currentStep);
            ParticleDepositStage{}(currentStep);
            (*emfCurrentCoupler)(currentStep, *fieldSolverStage);
            fieldSolverStage->update_postCurrent(currentStep);
        }

        void writeStepOutputs(uint32_t currentStep) override
        {
            backgroundFieldStage->applyDumpInclusion(currentStep);
            CheckpointedSimBase::writeStepOutputs(currentStep);
        }

        void triggerModules(uint32_t currentStep) override
        {
            backgroundFieldStage->applyPluginInclusion(currentStep);
            CheckpointedSimBase::triggerModules(currentStep);
        }

        void windowSlideCheck(uint32_t currentStep) override
        {
            if(WindowSlider::sharedInstance().shouldSlideNow(currentStep))
            {
                performSlide(currentStep);
            }
        }

        void resetEverything(uint32_t currentStep) override
        {
            clearFieldBuffers(currentStep);
            meta::IndexSweep<AllSpeciesList, particles::InvokeReset<boost::mpl::_1>> clearSpeciesState;
            clearSpeciesState(currentStep);
        }

        void notify(uint32_t) override
        {
        }

        void pluginRelease() override
        {
            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

            CheckpointedSimBase::pluginRelease();

            fields::sponge::AbsorberBase::reset();

            dc.clean();
        }

        void performSlide(uint32_t currentStep)
        {
            DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();

            if(gc.performSlide())
            {
                log<codeLog::RUN_STATE>("performSlide in step %1%") % currentStep;
                resetEverything(currentStep);
                simulation::stage::ParticleSeeding{}(currentStep);
            }
        }

        virtual void attachInitDriver(StartupController& initDriver)
        {
            ACCLIB_ASSERT(&initDriver != nullptr);
            this->activeInitDriver = &initDriver;
        }

        TilingDesc* getTilingDescription()
        {
            return cellSetup.get();
        }

    protected:
        std::shared_ptr<DeviceMemoryPool> memPool;

        std::shared_ptr<fields::FieldUpdater> fieldSolverStage;
        std::shared_ptr<simulation::stage::CurrentToFieldAdder> emfCurrentCoupler;
        std::shared_ptr<simulation::stage::AmbientFieldStage> backgroundFieldStage;
        std::shared_ptr<simulation::stage::BackgroundCurrentStage> backgroundCurrentStage;

        std::shared_ptr<simulation::stage::SynchrotronEmission> radiationStage;

        simulation::stage::FieldDampingStage boundaryDamper;

        simulation::stage::ParticleEdgeOptions particleEdgeRules;

        simulation::stage::RuntimeFilePath densityFileLoader;

        StartupController* activeInitDriver{nullptr};

        std::unique_ptr<TilingDesc> cellSetup;

        std::vector<uint32_t> devices;
        std::vector<uint32_t> gridSize;
        NdVector<spatialDims> gpuCellExtent;
        std::vector<uint32_t> periodicFlags;

        std::vector<std::string> cellSplitPatterns;

        struct MovingWindowOptions
        {
            bool enabled{false};
            int32_t stopStep{-1};
            scalar_64 triggerRatio{0.0};
        };
        MovingWindowOptions windowMotion;

        bool showVersionBanner{false};
        bool autoResizeDomain = true;
        uint32_t ranksPerDevice = 1u;
        bool skipRun{false};
        bool sharedHostDeviceMemory{false};

    private:
        void logFreeDeviceMemory(char const* message) const
        {
            if(codeLog::active_levels & codeLog::ALLOCATION::lvl)
            {
                size_t const freeDeviceBytes = queryFreeDeviceBytes();
                log<codeLog::ALLOCATION>(message) % (freeDeviceBytes / 1024 / 1024);
            }
        }

        size_t queryFreeDeviceBytes() const
        {
            bool const devicePooledByRanks = ranksPerDevice >= 2u;
            DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();
            if(devicePooledByRanks)
            {
                REQUIRE_MPI_SUCCESS(MPI_Barrier(gc.getCommLink().getCartComm()));
            }

            size_t queryFreeDeviceBytes = 0u;
            size_t totalDeviceBytes = 0u;

            Environment<>::get().DeviceMemoryQuery().queryDeviceMemory(&queryFreeDeviceBytes, &totalDeviceBytes);

            size_t stepSize = 16llu * 1024 * 1024;
            if(queryFreeDeviceBytes >= stepSize)
                queryFreeDeviceBytes -= stepSize;

            if(devicePooledByRanks)
            {
                queryFreeDeviceBytes /= ranksPerDevice;
                REQUIRE_MPI_SUCCESS(MPI_Barrier(gc.getCommLink().getCartComm()));
            }

            size_t allocatableBytes = queryFreeDeviceBytes;
            bool probeBufferOk = false;
            std::optional<::alpaka::Buf<AcceleratorDevice, std::byte, DimensionTag<1>, size_t>> scratchBuffer{};

            do
            {
                try
                {
                    auto probeAlloc = alpaka::allocBuf<std::byte, size_t>(
                        acclib::manager::Device<AcceleratorDevice>::get().current(),
                        allocatableBytes);
                    scratchBuffer = probeAlloc;
                    probeBufferOk = true;
                }
                catch(...)
                {
                    if(allocatableBytes < stepSize)
                        stepSize = std::min(allocatableBytes, stepSize / 2u);
                    allocatableBytes -= stepSize;
                    probeBufferOk = false;
                }
            } while(!probeBufferOk && allocatableBytes != 0u);

            if(allocatableBytes < queryFreeDeviceBytes)
            {
                acclib::log<codeLog::ALLOCATION>(
                    "WARNING (not critical): Reported free memory by the driver %1% byte can not be allocated, "
                    "reducing free memory to %2% byte.")
                    % queryFreeDeviceBytes % allocatableBytes;
            }

            if(devicePooledByRanks)
            {
                REQUIRE_MPI_SUCCESS(MPI_Barrier(gc.getCommLink().getCartComm()));
            }

            return allocatableBytes;
        }

        void registerFieldBuffers(DatasetRegistry& dataHub)
        {
            auto magneticField = std::make_unique<MagneticField>(*cellSetup);
            dataHub.consume(std::move(magneticField));
            auto electricField = std::make_unique<ElectricField>(*cellSetup);
            dataHub.consume(std::move(electricField));
            auto currentDensityField = std::make_unique<CurrentField>(*cellSetup);
            dataHub.consume(std::move(currentDensityField));
            for(uint32_t slot = 0; slot < fieldScratchNumSlots; ++slot)
            {
                auto fieldScratch = std::make_unique<FieldScratch>(*cellSetup, slot);
                dataHub.consume(std::move(fieldScratch));
            }
        }

        void clearFieldBuffers(uint32_t const currentStep)
        {
            auto clearOneField = [currentStep](std::string const name)
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto const hasFieldEntry = dc.isMarkedToDrop(name);
                if(hasFieldEntry)
                {
                    using ResettableField = FieldMappingHelper<TilingDesc>;
                    auto field = std::dynamic_pointer_cast<ResettableField>(dc.get<IManagedData>(name));
                    if(field)
                        field->reset(currentStep);
                }
            };

            std::array<std::string, 4> const resettableFieldIds{
                {ElectricField::getName(),
                 MagneticField::getName(),
                 fields::sponge::pml::ElectricField::getName(),
                 fields::sponge::pml::MagneticField::getName()}};
            for(auto const& resettableId : resettableFieldIds)
                clearOneField(resettableId);
        }
    };
}
