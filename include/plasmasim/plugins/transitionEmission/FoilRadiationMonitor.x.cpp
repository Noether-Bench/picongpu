
#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/plugins/transitionEmission/FoilRadiationMonitor_kernel.hpp"

#    include "plasmasim/particles/filter/filter.hpp"
#    include "plasmasim/particles/param.hpp"
#    include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#    include "plasmasim/plugins/IStatelessPlugin.hpp"
#    include "plasmasim/plugins/IMappedPlugin.hpp"
#    include "plasmasim/plugins/PluginCatalog.hpp"
#    include "plasmasim/plugins/common/particleMeshDataAttributes.hpp"
#    include "plasmasim/plugins/common/particleMeshDataFileSuffix.hpp"
#    include "plasmasim/plugins/common/particleMeshDataVersion_iface.hpp"
#    include "plasmasim/plugins/common/particleMeshDataMetaWriter.hpp"
#    include "plasmasim/plugins/common/textHelpers.hpp"
#    include "plasmasim/plugins/misc/misc.hpp"
#    include "plasmasim/plugins/multi/multi.hpp"
#    include "plasmasim/plugins/farFieldEmission/VectorAliases.hpp"
#    include "plasmasim/plugins/transitionEmission/applyParticleFilter.hpp"
#    include "plasmasim/plugins/transitionEmission/freqGrids/EvenlySpacedFrequencies.hpp"
#    include "plasmasim/plugins/transitionEmission/freqGrids/ExplicitFrequencies.hpp"
#    include "plasmasim/plugins/transitionEmission/freqGrids/LogSpacedFrequencies.hpp"
#    include "plasmasim/plugins/transitionEmission/param.hpp"
#    include "plasmasim/simulation/control/WindowSlider.hpp"

#    include <acclib/dataHandling/DatasetRegistry.hpp>
#    include <acclib/workerTeam/workerTeam.hpp>
#    include <acclib/math/Complex.hpp>
#    include <acclib/math/operation.hpp>
#    include <acclib/mpi/MPISubgroupReducer.hpp>
#    include <acclib/mpi/reductionStrategies/Reduce.hpp>
#    include <acclib/traits/TagPresence.hpp>

#    include <boost/filesystem.hpp>

#    include <chrono>
#    include <cmath>
#    include <cstdlib>
#    include <ctime>
#    include <fstream>
#    include <iostream>
#    include <memory>
#    include <string>
#    include <vector>

namespace plasmasim
{
    namespace plugins
    {
        namespace transitionEmission
        {
            using namespace acclib;

            using phasor_X = alpaka::Complex<scalar_X>;

            template<typename SpeciesStorageType>
            class FoilRadiationMonitor : public plugins::multi::IVariant
            {
            private:
                struct Help : public plugins::multi::IVariantFactory
                {
                    std::shared_ptr<IVariant> create(
                        std::shared_ptr<IVariantFactory>& help,
                        size_t const id,
                        TilingDesc* cellSetup) override
                    {
                        return std::shared_ptr<IVariant>(
                            new FoilRadiationMonitor<SpeciesStorageType>(help, id, cellSetup));
                    }

                    plugins::multi::Option<std::string> triggerInterval
                        = {"period", "enable plugin [for each n-th step]"};
                    plugins::multi::Option<std::string> optionFileStem
                        = {"file", "file name to store transition farFieldEmission in: ", "transRad"};
                    plugins::multi::Option<std::string> optionOutputBackend
                        = {"ext",
                           "openPMD filename extension. This controls the"
                           "backend drawn by the openPMD API. Available extensions: ["
                               + openPMD::describeExtensionList() + "]",
                           openPMD::selectFileSuffix().c_str()};
                    plugins::multi::Option<bool> optionAsciiOutput
                        = {"datOutput",
                           "optional output: transition farFieldEmission as a readable text file, 1==enabled",
                           0};
                    plugins::multi::Option<scalar_X> foilLocationYSI
                        = {"foilLocationY",
                           "position (in y-direction) of the virtual foil to calculate the transition farFieldEmission "
                           "[in meter]. Is a relative offset to the moving window if foilMovesWithWindow is enabled",
                           0};
                    plugins::multi::Option<bool> foilMovesWithWindow
                        = {"foilMovesWithWindow",
                           "optional parameter: If enabled, the virtual foil moves together with the moving window "
                           "0==disabled",
                           0};

                    void declareOptions(
                        boost::program_options::options_description& desc,
                        std::string const& parentPrefix = std::string{}) override
                    {
                        triggerInterval.declareOptions(desc, parentPrefix + prefix);
                        optionFileStem.declareOptions(desc, parentPrefix + prefix);
                        optionOutputBackend.declareOptions(desc, parentPrefix + prefix);
                        optionAsciiOutput.declareOptions(desc, parentPrefix + prefix);
                        foilLocationYSI.declareOptions(desc, parentPrefix + prefix);
                        foilMovesWithWindow.declareOptions(desc, parentPrefix + prefix);
                    }

                    void expandOptions(
                        boost::program_options::options_description& desc,
                        std::string const& parentPrefix = std::string{}) override
                    {
                    }

                    void checkOptionValues() override
                    {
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

                    std::string const name = "FoilRadiationMonitor";
                    std::string const description
                        = "Calculate transition farFieldEmission of given specified particle species.";
                    std::string const prefix = SpeciesStorageType::PageType::getName() + std::string("_transRad");
                };

                using TileCellSize = TilingDesc::TileCellSize;

                using radiationLog = plugins::farFieldEmission::PlasmaSimVerboseRadiation;

                //! one value per (frequency, observer) pair
                using SpectrumStore = GridStore<scalar_X, AXES1>;
                using AmplitudeStore = GridStore<phasor_X, AXES1>;

                std::unique_ptr<SpectrumStore> incoherentFoilRadiation;
                std::unique_ptr<AmplitudeStore> cohFoilRadiationPara;
                std::unique_ptr<AmplitudeStore> cohFoilRadiationPerp;
                std::unique_ptr<SpectrumStore> numPtcls;

                transitionEmission::freqGrids::InitFrequencyFunctor frequencyInitializer;
                transitionEmission::freqGrids::FrequencyFunctor frequencyFunctor;

                std::vector<scalar_X> scratchIncoherent;
                std::vector<phasor_X> scratchCOHpara;
                std::vector<phasor_X> scratchCOHperp;
                std::vector<scalar_X> scratchParticleCount;
                std::vector<scalar_X> totalFoilRadiation;
                uint32_t stepDuration;

                std::string pluginName;
                std::string leavingSpecies;
                std::string outputPrefix;
                std::string fileStem;
                std::string fileFormatTag;

                bool isRootRank = false;
                uint32_t currentStep = 0;

                mpi::MPISubgroupReducer reduce;

                TilingDesc* m_cellLayout = nullptr;
                std::shared_ptr<Help> m_helpHandle;
                size_t m_instanceId;

                bool asciiOutputEnabled;
                scalar_X foilLocationYSI;
                bool foilMovesWithWindow;

            public:
                FoilRadiationMonitor(
                    std::shared_ptr<plugins::multi::IVariantFactory>& help,
                    size_t const id,
                    TilingDesc* cellSetup)
                    : m_cellLayout(cellSetup)
                    , m_helpHandle(std::static_pointer_cast<Help>(help))
                    , m_instanceId(id)
                {
                    fileStem = SpeciesStorageType::PageType::getName() + "_" + m_helpHandle->optionFileStem.get(m_instanceId);
                    fileFormatTag = m_helpHandle->optionOutputBackend.get(m_instanceId);

                    foilLocationYSI = m_helpHandle->foilLocationYSI.get(m_instanceId);
                    asciiOutputEnabled = m_helpHandle->optionAsciiOutput.get(m_instanceId);
                    foilMovesWithWindow = m_helpHandle->foilMovesWithWindow.get(m_instanceId);

                    init();
                }

                ~FoilRadiationMonitor() override = default;

                void notify(uint32_t currentStep) override
                {
                    log<radiationLog::RUN_STATE>("Transition Radition (%1%): calculate time step %2% ") % leavingSpecies
                        % currentStep;

                    clearDeviceBuffers();
                    this->currentStep = currentStep;
                    calculateFoilRadiation(currentStep);

                    log<radiationLog::RUN_STATE>("Transition Radition (%1%): finished time step %2% ") % leavingSpecies
                        % currentStep;

                    transferDeviceDataToMaster();
                    writeFoilRadiationText();

                    log<radiationLog::RUN_STATE>("Transition Radition (%1%): printed to table %2% ") % leavingSpecies
                        % currentStep;
                }

                static std::shared_ptr<plugins::multi::IVariantFactory> buildHelp()
                {
                    return std::shared_ptr<plugins::multi::IVariantFactory>(new Help{});
                }

            private:
                void clearDeviceBuffers()
                {
                    incoherentFoilRadiation->getDeviceStore().reset(false);
                    cohFoilRadiationPara->getDeviceStore().reset(false);
                    cohFoilRadiationPerp->getDeviceStore().reset(false);
                    numPtcls->getDeviceStore().reset(false);

                    for(unsigned int i = 0; i < frequencyObserverCount(); ++i)
                    {
                        scratchIncoherent[i] = 0;
                        scratchCOHpara[i] = 0;
                        scratchCOHperp[i] = 0;
                        scratchParticleCount[i] = 0;
                        if(isRootRank)
                        {
                            totalFoilRadiation[i] = 0;
                        }
                    }
                }

                void init()
                {
                    scratchIncoherent.resize(frequencyObserverCount());
                    scratchCOHpara.resize(frequencyObserverCount());
                    scratchCOHperp.resize(frequencyObserverCount());
                    scratchParticleCount.resize(frequencyObserverCount());

                    isRootRank = reduce.isResultReady(mpi::reductionStrategies::Reduce());

                    Environment<>::get().ModuleConnector().setTriggerPeriod(this, m_helpHandle->triggerInterval.get(m_instanceId));

                    incoherentFoilRadiation = std::make_unique<SpectrumStore>(NdVector<AXES1>(frequencyObserverCount()));
                    cohFoilRadiationPara = std::make_unique<AmplitudeStore>(NdVector<AXES1>(frequencyObserverCount()));
                    cohFoilRadiationPerp = std::make_unique<AmplitudeStore>(NdVector<AXES1>(frequencyObserverCount()));
                    numPtcls = std::make_unique<SpectrumStore>(NdVector<AXES1>(frequencyObserverCount()));

                    frequencyInitializer.Init(tabulatedFrequencies::tablePath);
                    frequencyFunctor = frequencyInitializer.makeFunctor();

                    if(isRootRank)
                    {
                        totalFoilRadiation.resize(frequencyObserverCount());
                        for(unsigned int i = 0; i < frequencyObserverCount(); ++i)
                        {
                            totalFoilRadiation[i] = 0;
                        }
                    }
                }

                void fetchRadiationFromDevice()
                {
                    incoherentFoilRadiation->downloadToHost();
                    eventHub::currentTransactionEvent().awaitTaskDone();
                    cohFoilRadiationPara->downloadToHost();
                    eventHub::currentTransactionEvent().awaitTaskDone();
                    cohFoilRadiationPerp->downloadToHost();
                    eventHub::currentTransactionEvent().awaitTaskDone();
                    numPtcls->downloadToHost();
                    eventHub::currentTransactionEvent().awaitTaskDone();
                }

                static unsigned int frequencyObserverCount()
                {
                    return transitionEmission::freqGrids::numFreqSamples
                           * transitionEmission::parameters::numObservers;
                }

                void reduceAmplitudesToMaster()
                {
                    auto const sumOnRoot = [this](auto& target, auto& sourceField)
                    {
                        reduce(
                            acclib::math::operation::Add(),
                            target.data(),
                            sourceField.getHostStore().data(),
                            frequencyObserverCount(),
                            mpi::reductionStrategies::Reduce());
                    };
                    sumOnRoot(scratchIncoherent, *incoherentFoilRadiation);
                    sumOnRoot(scratchCOHpara, *cohFoilRadiationPara);
                    sumOnRoot(scratchCOHperp, *cohFoilRadiationPerp);
                    sumOnRoot(scratchParticleCount, *numPtcls);
                }

                void writeFoilRadiationText()
                {
                    if(isRootRank)
                    {
                        std::stringstream step_text;
                        step_text << currentStep;

                        if(asciiOutputEnabled)
                        {
                            writeAmplitudeText(totalFoilRadiation, fileStem + "_" + step_text.str() + ".dat");
                        }
                        writeFoilRadiationSeries(currentStep);
                    }
                }

                void transferDeviceDataToMaster()
                {
                    fetchRadiationFromDevice();
                    reduceAmplitudesToMaster();
                    combineRadiationContributions(
                        scratchIncoherent,
                        scratchCOHpara,
                        scratchCOHperp,
                        scratchParticleCount,
                        totalFoilRadiation);
                }

                void combineRadiationContributions(
                    std::vector<scalar_X> const& incoherentRadiationArray,
                    std::vector<phasor_X> const& cohParaArray,
                    std::vector<phasor_X> const& cohPerpArray,
                    std::vector<scalar_X> const& particleCountArray,
                    std::vector<scalar_X>& destinationArray)
                {
                    if(isRootRank)
                    {
                        for(unsigned int i = 0; i < frequencyObserverCount(); ++i)
                        {
                            scalar_X const cohPara = acclib::math::norm(cohParaArray[i]);
                            scalar_X const cohPerp = acclib::math::norm(cohPerpArray[i]);
                            if(particleCountArray[i] != 0.0)
                            {
                                destinationArray[i]
                                    = (incoherentRadiationArray[i] + (particleCountArray[i] - 1.0) * (cohPara + cohPerp) / particleCountArray[i]);
                            }
                            else
                                destinationArray[i] = 0.0;
                        }
                    }
                }

                void writeAmplitudeText(std::vector<scalar_X> const& values, std::string name)
                {
                    std::ofstream dumpFile;
                    dumpFile.open(name.c_str(), std::ofstream::out | std::ostream::trunc);
                    if(!dumpFile)
                    {
                        std::cerr << "Can't open file [" << name << "] for output, disable plugin output. "
                                  << std::endl;
                        isRootRank = false;
                    }
                    else
                    {
                        dumpFile << "# \t";
                        dumpFile << transitionEmission::freqGrids::toParameterString();
                        dumpFile << transitionEmission::parameters::numAzimuth << "\t";
                        dumpFile << transitionEmission::parameters::azimuthMin << "\t";
                        dumpFile << transitionEmission::parameters::azimuthMax << "\t";
                        dumpFile << transitionEmission::parameters::numPolar << "\t";
                        dumpFile << transitionEmission::parameters::polarMin << "\t";
                        dumpFile << transitionEmission::parameters::polarMax << "\t";
                        dumpFile << std::endl;

                        for(unsigned int direction_index = 0;
                            direction_index < transitionEmission::parameters::numObservers;
                            ++direction_index)
                        {
                            for(unsigned spectrum_index = 0; spectrum_index < transitionEmission::freqGrids::numFreqSamples;
                                ++spectrum_index)
                            {
                                constexpr scalar_X foilRadiationUnit
                                    = sim.si.getElementaryCharge() * sim.si.getElementaryCharge()
                                      * (1.0 / (4 * PI * sim.si.getPermittivity() * PI * PI * sim.si.getLightVelocity()));
                                dumpFile
                                    << values[direction_index * transitionEmission::freqGrids::numFreqSamples + spectrum_index]
                                           * foilRadiationUnit
                                    << "\t";

                            }

                            dumpFile << std::endl;
                        }

                        dumpFile.flush();
                        dumpFile << std::endl;

                        if(dumpFile.fail())
                            std::cerr << "Error on flushing file [" << name << "]. " << std::endl;

                        dumpFile.close();
                    }
                }

                void writeFoilRadiationSeries(uint32_t currentStep)
                {
                    std::stringstream filename;
                    filename << fileStem << "_%T." << fileFormatTag;

                    ::openPMD::Series series(filename.str(), ::openPMD::Access::CREATE);

                    auto const describeMesh = [](::openPMD::Mesh& mesh, std::vector<std::string> const& axisLabels)
                    {
                        mesh.setAxisLabels(axisLabels);
                        mesh.setDataOrder(::openPMD::Mesh::DataOrder::C);
                        mesh.setGridUnitSI(1);
                        mesh.setGridSpacing(std::vector<double>{1, 1, 1});
                        mesh.setGeometry(::openPMD::Mesh::Geometry::cartesian);
                    };

                    ::openPMD::Extent extent
                        = {static_cast<unsigned long int>(transitionEmission::freqGrids::numFreqSamples),
                           static_cast<unsigned long int>(parameters::numAzimuth),
                           static_cast<unsigned long int>(parameters::numPolar)};
                    ::openPMD::Offset offset = {0, 0, 0};
                    ::openPMD::Datatype datatype = ::openPMD::determineDatatype<scalar_X>();
                    ::openPMD::Dataset dataset{datatype, extent};

                    auto iteration = series.writeIterations()[currentStep];
                    auto transitionEmission = iteration.meshes["transitionradiation"];

                    describeMesh(transitionEmission, {"angFreq index", "phi index", "theta index"});
                    scalar_X currentFoilLocationYSI = currentFoilLocationY(currentStep) * sim.unit.length();
                    transitionEmission.setAttribute<scalar_X>("foilLocationY", currentFoilLocationYSI);

                    transitionEmission.setUnitDimension(
                        std::map<::openPMD::UnitDimension, double>{
                            {::openPMD::UnitDimension::L, 2.0},
                            {::openPMD::UnitDimension::M, 1.0},
                            {::openPMD::UnitDimension::T, -1.0}});

                    transitionEmission.resetDataset(dataset);

                    transitionEmission.setUnitSI(
                        sim.si.getElementaryCharge() * sim.si.getElementaryCharge()
                        * (1.0 / (4 * PI * sim.si.getPermittivity() * PI * PI * sim.si.getLightVelocity())));

                    auto span = transitionEmission.storeChunk<scalar_X>(offset, extent);
                    auto transitionDataView = span.currentBuffer();

                    for(unsigned int direction_index = 0; direction_index < transitionEmission::parameters::numObservers;
                        ++direction_index)
                    {
                        int const i = direction_index / parameters::numAzimuth;
                        int const j = direction_index % parameters::numAzimuth;

                        for(unsigned int k = 0; k < transitionEmission::freqGrids::numFreqSamples; ++k)
                        {
                            int const index = (k * parameters::numAzimuth + j) * parameters::numPolar + i;
                            transitionDataView[index] = static_cast<scalar_X>(
                                totalFoilRadiation[direction_index * transitionEmission::freqGrids::numFreqSamples + k]);
                        }
                    }

                    ::openPMD::Extent extentFrequency
                        = {static_cast<unsigned long int>(transitionEmission::freqGrids::numFreqSamples), 1, 1};
                    ::openPMD::Offset offsetFrequency = {0, 0, 0};
                    ::openPMD::Datatype datatypeFrequency = ::openPMD::determineDatatype<scalar_X>();
                    ::openPMD::Dataset datasetFrequency{datatypeFrequency, extentFrequency};

                    auto angFreq = iteration.meshes["detector angFreq"];

                    describeMesh(angFreq, {"angFreq", "", ""});

                    angFreq.setUnitDimension(
                        std::map<::openPMD::UnitDimension, double>{{::openPMD::UnitDimension::T, -1.0}});

                    angFreq.resetDataset(datasetFrequency);

                    angFreq.setUnitSI(1.0 / sim.unit.time());

                    auto chunkFrequency = angFreq.storeChunk<scalar_X>(offsetFrequency, extentFrequency);
                    auto chunkBufferFrequency = chunkFrequency.currentBuffer();

                    for(unsigned int i = 0; i < transitionEmission::freqGrids::numFreqSamples; ++i)
                    {
                        chunkBufferFrequency[i] = static_cast<scalar_X>(frequencyFunctor(i));
                    }

                    ::openPMD::Extent extentAzimuth
                        = {1, static_cast<unsigned long int>(transitionEmission::parameters::numAzimuth), 1};
                    ::openPMD::Offset offsetAzimuth = {0, 0, 0};
                    ::openPMD::Datatype datatypeAzimuth = ::openPMD::determineDatatype<scalar_X>();
                    ::openPMD::Dataset datasetAzimuth{datatypeAzimuth, extentAzimuth};

                    auto phi = iteration.meshes["detector phi"];

                    describeMesh(phi, {"", "phi", ""});

                    phi.setUnitDimension(std::map<::openPMD::UnitDimension, double>{});

                    phi.resetDataset(datasetAzimuth);

                    phi.setUnitSI(1.0);

                    auto chunkAzimuth = phi.storeChunk<scalar_X>(offsetAzimuth, extentAzimuth);
                    auto chunkBufferAzimuth = chunkAzimuth.currentBuffer();

                    if(transitionEmission::parameters::numAzimuth > 1)
                    {
                        for(unsigned int i = 0; i < transitionEmission::parameters::numAzimuth; ++i)
                        {
                            chunkBufferAzimuth[i]
                                = parameters::azimuthMin
                                  + i * (parameters::azimuthMax - parameters::azimuthMin) / (parameters::numAzimuth - 1.0);
                        }
                    }
                    else
                    {
                        chunkBufferAzimuth[0] = parameters::azimuthMin;
                    }

                    ::openPMD::Extent extentPolar = {1, 1, transitionEmission::parameters::numPolar};
                    ::openPMD::Offset offsetPolar = {0, 0, 0};
                    ::openPMD::Datatype datatypePolar = ::openPMD::determineDatatype<scalar_X>();
                    ::openPMD::Dataset datasetPolar{datatypePolar, extentPolar};

                    auto theta = iteration.meshes["detector theta"];

                    describeMesh(theta, {"", "", "theta"});

                    theta.setUnitDimension(std::map<::openPMD::UnitDimension, double>{});

                    theta.resetDataset(datasetPolar);

                    theta.setUnitSI(1.0);

                    auto chunkPolar = theta.storeChunk<scalar_X>(offsetPolar, extentPolar);
                    auto chunkBufferPolar = chunkPolar.currentBuffer();

                    if(transitionEmission::parameters::numPolar > 1)
                    {
                        for(unsigned int i = 0; i < transitionEmission::parameters::numPolar; ++i)
                        {
                            chunkBufferPolar[i]
                                = parameters::polarMin
                                  + i * (parameters::polarMax - parameters::polarMin) / (parameters::numPolar - 1.0);
                        }
                    }
                    else
                    {
                        chunkBufferPolar[0] = parameters::polarMin;
                    }

                    series.iterations[currentStep].close();
                }

                void restart(uint32_t restartIteration, std::string const& resumeFolder) override
                {
                }

                void checkpoint(uint32_t currentStep, std::string const& checkpointFolder) override
                {
                }

                void calculateFoilRadiation(uint32_t currentStep)
                {
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto particles = dc.get<SpeciesStorageType>(SpeciesStorageType::PageType::getName());

                    transitionEmission::applyParticleFilter(particles, currentStep);

                    auto const gridDim_observer = transitionEmission::parameters::numObservers;


                    NdVector<spatialDims> partitionExtent(m_cellLayout->getCellLayout().coreExtentND());
                    uint32_t const slideCount = WindowSlider::sharedInstance().readSlidesDone(currentStep);
                    GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                    NdVector<spatialDims> globalOrigin(gridPartition.getLocalRegion().offset);
                    globalOrigin.y() += (partitionExtent.y() * slideCount);

                    scalar_X currentFoilLocationYCode = currentFoilLocationY(currentStep);

                    ACCLIB_LOCKSTEP_KERNEL(KernelFoilRadiationParticles{})
                        .config(gridDim_observer, *particles)(
                            particles->getDevicePtclBox(),
                            globalOrigin,
                            *m_cellLayout,
                            gridPartition.getGlobalRegion().size,
                            currentFoilLocationYCode,
                            frequencyFunctor,

                            incoherentFoilRadiation->getDeviceStore().getAccessor(),
                            numPtcls->getDeviceStore().getAccessor(),
                            cohFoilRadiationPara->getDeviceStore().getAccessor(),
                            cohFoilRadiationPerp->getDeviceStore().getAccessor());
                }

                scalar_X currentFoilLocationY(uint32_t currentStep)
                {
                    scalar_X foilLocationYCode = foilLocationYSI / sim.unit.length();
                    if(foilMovesWithWindow)
                    {
                        auto& windowRef = WindowSlider::sharedInstance();
                        scalar_X windowShiftCellsY = windowRef.slideOriginOffsetCells(currentStep)[1];
                        foilLocationYCode += windowShiftCellsY * sim.scaledUnits.getCellExtent()[1];
                    }
                    return foilLocationYCode;
                }
            };

        }
    }

    namespace particles
    {
        namespace traits
        {
            template<typename T_ParticleGroup, typename T_AnySpecies>
            struct SpeciesSuitableForSolver<
                T_ParticleGroup,
                plugins::transitionEmission::FoilRadiationMonitor<T_AnySpecies>>
            {
                using PageType = typename T_ParticleGroup::PageType;

                using NeededIdentifiers = MakeList_t<weighting, momentum, position<>>;

                using SpeciesCarriesIdentifiers =
                    typename acclib::traits::CarriesIdentifiers<PageType, NeededIdentifiers>::type;

                using SpeciesCarriesMass = typename acclib::traits::FlagPresence<PageType, relativeMass<>>::type;

                using SpeciesCarriesCharge = typename acclib::traits::FlagPresence<PageType, relativeCharge<>>::type;

                using SpeciesHasFoilRadiationMask = typename acclib::traits::TagPresence<PageType, transitionEmissionMask>::type;

                using type = acclib::mp_and<SpeciesCarriesIdentifiers, SpeciesCarriesMass, SpeciesCarriesCharge, SpeciesHasFoilRadiationMask>;
            };
        }
    }
}

CODE_REGISTER_SPECIES_PLUGIN(
    plasmasim::plugins::multi::Master<plasmasim::plugins::transitionEmission::FoilRadiationMonitor<boost::mpl::_1>>);
#endif
