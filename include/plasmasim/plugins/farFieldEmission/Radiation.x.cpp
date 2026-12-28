
#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/plugins/farFieldEmission/Emission_kernel.hpp"

#    include "plasmasim/particles/filter/filter.hpp"
#    include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#    include "plasmasim/plugins/IMappedPlugin.hpp"
#    include "plasmasim/plugins/PluginCatalog.hpp"
#    include "plasmasim/plugins/common/particleMeshDataFileSuffix.hpp"
#    include "plasmasim/plugins/common/particleMeshDataVersion_iface.hpp"
#    include "plasmasim/plugins/common/textHelpers.hpp"
#    include "plasmasim/plugins/farFieldEmission/applyParticleFilter.hpp"
#    include "plasmasim/plugins/farFieldEmission/freqGrids/emission_uniform_frequency.hpp"
#    include "plasmasim/plugins/farFieldEmission/freqGrids/emission_tabulated_frequency.hpp"
#    include "plasmasim/plugins/farFieldEmission/freqGrids/emission_log_frequency.hpp"
#    include "plasmasim/plugins/farFieldEmission/param.hpp"

#    include <acclib/dataHandling/DatasetRegistry.hpp>
#    include <acclib/filesystem.hpp>
#    include <acclib/workerTeam/workerTeam.hpp>
#    include <acclib/mappings/simulation/Filesystem.hpp>
#    include <acclib/math/operation.hpp>
#    include <acclib/mpi/MPISubgroupReducer.hpp>
#    include <acclib/mpi/reductionStrategies/Reduce.hpp>
#    include <acclib/traits/TagPresence.hpp>

#    include <algorithm>
#    include <complex>
#    include <cstdlib>
#    include <fstream>
#    include <iostream>
#    include <memory>
#    include <optional>
#    include <string>
#    include <vector>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            using namespace acclib;

            namespace po = boost::program_options;

            namespace recordLabelIds
            {
                enum meshRecordKindEnum
                {
                    ComplexFieldSum = 0,
                    DirectionLabel = 1,
                    SpectrumLabel = 2
                };

                inline std::string const amplitudeRecordName(int index)
                {
                    std::string const path("ComplexFieldSum");

                    if(index == -1)
                        return path;

                    std::string const componentNameList[] = {"x_Re", "x_Im", "y_Re", "y_Im", "z_Re", "z_Im"};

                    return componentNameList[index];
                }

                inline std::string const directionRecordName(int index)
                {
                    std::string const path("DetectorDirection");

                    if(index == -1)
                        return path;

                    std::string const componentNameList[] = {"x", "y", "z"};

                    return componentNameList[index];
                }

                inline std::string const spectrumRecordName(int index)
                {
                    std::string const path("DetectorFrequency");

                    if(index == -1)
                        return path;

                    std::string const componentNameList[] = {"angFreq"};

                    return componentNameList[index];
                }

                inline std::string const recordLabelName(int index)
                {
                    switch(index)
                    {
                    case ComplexFieldSum:
                        return amplitudeRecordName(-1);
                    case DirectionLabel:
                        return directionRecordName(-1);
                    case SpectrumLabel:
                        return spectrumRecordName(-1);
                    default:
                        return std::string("this-record-does-not-exist");
                    }
                }
            }


            template<class SpeciesStorageType>
            class Radiation : public IMappedPlugin
            {
                using ComplexFieldSum = plasmasim::plugins::farFieldEmission::ComplexFieldSum<>;

            private:
                typedef TilingDesc::TileCellSize TileCellSize;

                typedef PlasmaSimVerboseRadiation radiationLog;

                std::unique_ptr<GridStore<ComplexFieldSum, 2>> farFieldEmission;
                emission_sampling::InitFrequencyFunctor frequencyInitializer;
                emission_sampling::FrequencyFunctor frequencyFunctor;

                TilingDesc* cellSetup = nullptr;
                std::string triggerInterval;
                uint32_t dumpInterval = 0;
                uint32_t radFirstStep;
                uint32_t radStopStep;

                std::string pluginName;
                std::string leavingSpecies;
                std::string outputPrefix;
                std::string output_stem;
                bool totalRad = false;
                bool lastStepOutput = false;
                std::string lastStepOutputDir;
                std::string fromStartOutputDir;
                bool perDeviceOutput = false;
                std::string perDeviceOutputDir;
                NdVector<spatialDims> lastDeviceCoord;
                int jobCount;

                std::vector<ComplexFieldSum> timeAccumulated;
                std::vector<ComplexFieldSum> scratch_result;
                std::vector<vector_double> observerDirections;
                std::vector<scalar_64> sampledFrequencies;

                bool isRootRank = false;

                uint32_t currentStep = 0;
                uint32_t storedStepNumber = 0;

                std::string restartFolderPath;
                std::string detectorRecordsPath;

                mpi::MPISubgroupReducer reduce;
                static int const recordCount = 3;

                std::optional<::openPMD::Series> m_series;
                std::string outputFilePattern = "_%T." + openPMD::selectFileSuffix(openPMD::FileBackendChoice::ADIOS);
                std::string checkpointExtension
                    = openPMD::selectFileSuffix(openPMD::FileBackendChoice::ADIOS);
                std::string writerConfig = "{}";
                std::string checkpointConfig = "{}";
                bool writePerRankBlocks = false;

            public:
                Radiation()
                    : pluginName("Radiation: calculate the farFieldEmission of a species")
                    , leavingSpecies(SpeciesStorageType::PageType::getName())
                    , outputPrefix(leavingSpecies + std::string("_radiation"))
                    , output_stem(outputPrefix)
                    , detectorRecordsPath("DetectorMesh/")
                {
                    Environment<>::get().ModuleConnector().registerModule(this);
                }

                void notify(uint32_t currentStep) override
                {
                    if(currentStep < radFirstStep)
                        return;
                    if(radStopStep != 0 && currentStep > radStopStep)
                        return;

                    log<radiationLog::RUN_STATE>("Radiation (%1%): calculate time step %2% ") % leavingSpecies
                        % currentStep;

                    accumulateParticleRadiation<INNER + OUTER>(currentStep);

                    log<radiationLog::RUN_STATE>("Radiation (%1%): finished time step %2% ") % leavingSpecies
                        % currentStep;
                }

                void pluginDeclareOptions(po::options_description& desc) override
                {
                    desc.add_options()(
                        (outputPrefix + ".period").c_str(),
                        po::value<std::string>(&triggerInterval),
                        "enable plugin [for each n-th step]")(
                        (outputPrefix + ".dump").c_str(),
                        po::value<uint32_t>(&dumpInterval)->default_value(0),
                        "dump integrated farFieldEmission from last dumped step [for each n-th step] (0 = only print data at "
                        "end of simulation)")(
                        (outputPrefix + ".lastRadiation").c_str(),
                        po::bool_switch(&lastStepOutput),
                        "enable calculation of integrated farFieldEmission from last dumped step")(
                        (outputPrefix + ".lastStepOutputDir").c_str(),
                        po::value<std::string>(&lastStepOutputDir)->default_value("lastStepOutput"),
                        "folder in which the integrated farFieldEmission from last dumped step is written")(
                        (outputPrefix + ".totalRadiation").c_str(),
                        po::bool_switch(&totalRad),
                        "enable calculation of integrated farFieldEmission from start of simulation")(
                        (outputPrefix + ".fromStartOutputDir").c_str(),
                        po::value<std::string>(&fromStartOutputDir)->default_value("totalRad"),
                        "folder in which the integrated farFieldEmission from start of simulation is written")(
                        (outputPrefix + ".start").c_str(),
                        po::value<uint32_t>(&radFirstStep)->default_value(2),
                        "time index when farFieldEmission should start with calculation")(
                        (outputPrefix + ".end").c_str(),
                        po::value<uint32_t>(&radStopStep)->default_value(0),
                        "time index when farFieldEmission should end with calculation")(
                        (outputPrefix + ".perDeviceOutput").c_str(),
                        po::bool_switch(&perDeviceOutput),
                        "enable farFieldEmission output from each GPU individually")(
                        (outputPrefix + ".perDeviceOutputDir").c_str(),
                        po::value<std::string>(&perDeviceOutputDir)->default_value("perDeviceOutput"),
                        "folder in which the farFieldEmission of each GPU is written")(
                        (outputPrefix + ".jobCount").c_str(),
                        po::value<int>(&jobCount)->default_value(2),
                        "Number of independent jobs used for the farFieldEmission calculation.")(
                        (outputPrefix + ".outputFilePattern").c_str(),
                        po::value<std::string>(&outputFilePattern)
                            ->default_value(
                                "_%T_0_0_0." + openPMD::selectFileSuffix(openPMD::FileBackendChoice::HDF5)),
                        "Suffix for openPMD filename extension and iteration expansion pattern.")(
                        (outputPrefix + ".openPMDCheckpointExtension").c_str(),
                        po::value<std::string>(&checkpointExtension)
                            ->default_value(openPMD::selectFileSuffix(openPMD::FileBackendChoice::HDF5)),
                        "Filename extension for openPMD savedSteps.")(
                        (outputPrefix + ".writerConfig").c_str(),
                        po::value<std::string>(&writerConfig)->default_value("{}"),
                        "JSON/TOML configuration for initializing openPMD.")(
                        (outputPrefix + ".checkpointConfig").c_str(),
                        po::value<std::string>(&checkpointConfig)->default_value("{}"),
                        "JSON/TOML configuration for initializing openPMD checkpointer.")(
                        (outputPrefix + ".distributedAmplitude").c_str(),
                        po::value<bool>(&writePerRankBlocks)->default_value(false),
                        "Additionally output distributed amplitudes per MPI rank.");
                }

                std::string pluginDisplayName() const override
                {
                    return pluginName;
                }

                void setTilingDescription(TilingDesc* cellSetup) override
                {
                    this->cellSetup = cellSetup;
                }

                void restart(uint32_t stepDuration, std::string const resumeFolder) override
                {
                    if(triggerInterval.empty())
                        return;

                    if(isRootRank)
                    {

                        loadRestartAmplitudes(
                            timeAccumulated,
                            resumeFolder + "/" + leavingSpecies + std::string("_radRestart_"),
                            stepDuration,
                            *checkpointExtension.begin() == '.' ? checkpointExtension
                                                                          : '.' + checkpointExtension);
                        log<radiationLog::RUN_STATE>("Radiation (%1%): restart finished") % leavingSpecies;
                    }
                }

                void checkpoint(uint32_t stepDuration, std::string const resumeFolder) override
                {
                    if(triggerInterval.empty())
                        return;

                    fetchRadiationFromDevice();
                    reduceAmplitudesToMaster();
                    accumulateAmplitudesOverTime(scratch_result, timeAccumulated);

                    std::optional<::openPMD::Series> tmp;
                    saveAmplitudeSeries(
                        scratch_result,
                        resumeFolder,
                        leavingSpecies + std::string("_radRestart"),
                        OpenPMDWriteArgs{
                            tmp,
                            "_%T_0_0_0"
                                + (*checkpointExtension.begin() == '.'
                                       ? checkpointExtension
                                       : '.' + checkpointExtension),
                            checkpointConfig});
                }


            private:
                void pluginSetup() override
                {
                    if(!triggerInterval.empty())
                    {
                        if(jobCount <= 0)
                        {
                            std::cerr << "'jobCount' must be '>=1' value is adjusted from" << jobCount << " to '1'."
                                      << std::endl;
                            jobCount = 1;
                        }
                        scratch_result.resize(amplitudeElementCount(), ComplexFieldSum::zero());

                        isRootRank = reduce.isResultReady(mpi::reductionStrategies::Reduce());

                        farFieldEmission
                            = std::make_unique<GridStore<ComplexFieldSum, 2>>(NdVector<2>(amplitudeElementCount(), jobCount));

                        frequencyInitializer.Init(tabulated_frequencies::tablePath);
                        frequencyFunctor = frequencyInitializer.makeFunctor();

                        Environment<>::get().ModuleConnector().setTriggerPeriod(this, triggerInterval);
                        auto& fs = acclib::Filesystem::get();

                        if(isRootRank)
                        {
                            timeAccumulated.resize(amplitudeElementCount(), ComplexFieldSum::zero());

                            observerDirections.resize(parameters::num_observers);
                            for(uint32_t observerIndex = 0; observerIndex < parameters::num_observers; ++observerIndex)
                            {
                                observerDirections[observerIndex]
                                    = radiation_detector::detectorDirection(observerIndex);
                            }

                            sampledFrequencies.resize(emission_sampling::num_freq_samples);
                            for(uint32_t observerIndex = 0; observerIndex < emission_sampling::num_freq_samples;
                                ++observerIndex)
                            {
                                sampledFrequencies[observerIndex] = frequencyFunctor.get(observerIndex);
                            }
                        }

                        if(isRootRank)
                        {
                            fs.makeDirectory("radiationOpenPMD");
                            fs.applyDirectoryMode("radiationOpenPMD");
                        }


                        if(isRootRank && perDeviceOutput)
                        {
                            fs.makeDirectory(perDeviceOutputDir);
                            fs.applyDirectoryMode(perDeviceOutputDir);
                        }

                        if(isRootRank && totalRad)
                        {
                            fs.makeDirectory(fromStartOutputDir);
                            fs.applyDirectoryMode(fromStartOutputDir);
                        }
                        if(isRootRank && lastStepOutput)
                        {
                            fs.makeDirectory(lastStepOutputDir);
                            fs.applyDirectoryMode(lastStepOutputDir);
                        }
                    }
                }

                void pluginRelease() override
                {
                    if(!triggerInterval.empty())
                    {
                        GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                        NdVector<spatialDims> partitionExtent(gridPartition.getLocalRegion().size);
                        uint32_t const slideCount = WindowSlider::sharedInstance().readSlidesDone(currentStep);
                        NdVector<spatialDims> globalOrigin(gridPartition.getLocalRegion().offset);
                        globalOrigin.y() += (partitionExtent.y() * slideCount);

                        if(dumpInterval == 0)
                        {
                            transferDeviceDataToMaster();
                            writeAllOutputs(globalOrigin);
                        }
                    }
                }

                void fetchRadiationFromDevice()
                {
                    farFieldEmission->downloadToHost();
                    eventHub::currentTransactionEvent().awaitTaskDone();

                    auto amplitudeBox = farFieldEmission->getHostStore().getAccessor();
                    int amplitudeCount = amplitudeElementCount();
                    for(int jobPartIndex = 1; jobPartIndex < jobCount; ++jobPartIndex)
                        for(int amplitudeSlot = 0; amplitudeSlot < amplitudeCount; ++amplitudeSlot)
                        {
                            amplitudeBox(NdVector<2>(amplitudeSlot, 0)) += amplitudeBox(NdVector<2>(amplitudeSlot, jobPartIndex));
                        }
                }

                void saveDeviceOutput(NdVector<spatialDims> const currentDeviceCoord)
                {
                    if(perDeviceOutput)
                    {
                        if(lastDeviceCoord == currentDeviceCoord)
                        {
                            std::stringstream last_step_text;
                            std::stringstream current_step_text;
                            std::stringstream DeviceCoord_str;

                            last_step_text << storedStepNumber;
                            current_step_text << currentStep;

                            for(uint32_t spatialDimIdx = 0; spatialDimIdx < spatialDims; ++spatialDimIdx)
                                DeviceCoord_str << "_" << currentDeviceCoord[spatialDimIdx];

                            writeAmplitudeText(
                                farFieldEmission->getHostStore().data(),
                                perDeviceOutputDir + "/" + leavingSpecies + "_radPerGPU_pos" + DeviceCoord_str.str() + "_time_"
                                    + last_step_text.str() + "-" + current_step_text.str() + ".dat");
                        }
                        lastDeviceCoord = currentDeviceCoord;
                    }
                }

                static unsigned int amplitudeElementCount()
                {
                    return emission_sampling::num_freq_samples
                           * parameters::num_observers;
                }

                void reduceAmplitudesToMaster()
                {
                    reduce(
                        acclib::math::operation::Add(),
                        scratch_result.data(),
                        farFieldEmission->getHostStore().data(),
                        amplitudeElementCount(),
                        mpi::reductionStrategies::Reduce());
                }

                void accumulateAmplitudesOverTime(std::vector<ComplexFieldSum>& destinationArray, std::vector<ComplexFieldSum>& addendArray)
                {
                    if(isRootRank)
                    {
                        auto const destinationEnd = destinationArray.begin() + amplitudeElementCount();
                        std::transform(
                            destinationArray.begin(),
                            destinationEnd,
                            addendArray.begin(),
                            destinationArray.begin(),
                            [](ComplexFieldSum accumulated, ComplexFieldSum const& addend)
                            { return accumulated += addend; });
                    }
                }

                void writeLastStepText()
                {
                    if(isRootRank)
                    {
                        if(lastStepOutput)
                        {
                            std::stringstream step_text;
                            step_text << currentStep;

                            writeAmplitudeText(
                                scratch_result.data(),
                                lastStepOutputDir + "/" + output_stem + "_" + step_text.str() + ".dat");
                        }
                    }
                }

                void writeFromStartText()
                {
                    if(isRootRank)
                    {
                        if(totalRad)
                        {
                            std::stringstream step_text;
                            step_text << currentStep;

                            writeAmplitudeText(
                                timeAccumulated.data(),
                                fromStartOutputDir + "/" + output_stem + "_" + step_text.str() + ".dat");
                        }
                    }
                }

                void exportAmplitudesToSeries()
                {
                    saveAmplitudeSeries(
                        timeAccumulated,
                        std::string("radiationOpenPMD/"),
                        leavingSpecies + std::string("_radAmplitudes"),
                        OpenPMDWriteArgs{m_series, outputFilePattern, writerConfig});
                }

                void transferDeviceDataToMaster()
                {
                    fetchRadiationFromDevice();
                    reduceAmplitudesToMaster();
                    accumulateAmplitudesOverTime(timeAccumulated, scratch_result);
                }

                void writeAllOutputs(NdVector<spatialDims> const currentDeviceCoord)
                {
                    saveDeviceOutput(currentDeviceCoord);
                    writeLastStepText();
                    writeFromStartText();
                    exportAmplitudesToSeries();
                }

                static void setupDetectorMesh(::openPMD::Mesh& mesh, std::vector<std::string> const& axisLabels)
                {
                    mesh.setGeometry(::openPMD::Mesh::Geometry::cartesian);
                    mesh.setDataOrder(::openPMD::Mesh::DataOrder::C);
                    mesh.setGridSpacing(std::vector<double>{1.0, 1.0, 1.0});
                    mesh.setGridGlobalOffset(std::vector<double>{0.0, 0.0, 0.0});
                    mesh.setGridUnitSI(1.0);
                    mesh.setAxisLabels(axisLabels);
                }

                struct OpenPMDWriteArgs
                {
                    std::optional<::openPMD::Series>& series;
                    std::string const& extension;
                    std::string const& jsonConfig;
                };

                void saveAmplitudeSeries(
                    std::vector<ComplexFieldSum>& values,
                    std::string const& dir,
                    std::string const& name,
                    OpenPMDWriteArgs const& params)
                {
                    auto const& [series, extension, jsonConfig] = params;
                    std::ostringstream filename;
                    if(std::any_of(extension.begin(), extension.end(), [](char const c) { return c == '.'; }))
                    {
                        filename << name << extension;
                    }
                    else
                    {
                        filename << name << '.' << extension;
                    }

                    if(!series.has_value())
                    {
                        DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();
                        auto communicator = gc.getCommLink().getCartComm();
                        series = std::make_optional(
                            ::openPMD::Series(
                                dir + '/' + filename.str(),
                                ::openPMD::Access::CREATE,
                                communicator,
                                jsonConfig));

                        series->setMeshesPath(detectorRecordsPath);
                        std::string const software("PlasmaSim");
                        std::stringstream softwareVersion;
                        softwareVersion << PLASMASIM_VERSION_MAJOR << "." << PLASMASIM_VERSION_MINOR << "."
                                        << PLASMASIM_VERSION_PATCH;
                        if(!std::string(PLASMASIM_VERSION_LABEL).empty())
                            softwareVersion << "-" << PLASMASIM_VERSION_LABEL;
                        series->setSoftware(software, softwareVersion.str());

                        std::string author = Environment<>::get().RunDescription().getAuthorName();
                        if(author.length() > 0)
                            series->setAuthor(author);

                        std::string date = helper::getDateString("%F %T %z");
                        series->setDate(date);
                    }
                    else
                    {
                        auto output_name_str = filename.str();
                        auto pos = output_name_str.find_last_of('.');
                        if(pos != std::string::npos)
                        {
                            output_name_str = output_name_str.substr(0, pos);
                        }
                        if(series->name() != output_name_str)
                        {
                            throw std::runtime_error(
                                "[Radiation plugin] Internal error: openPMD Series from previous run of the plugin "
                                "was initiated with file name '"
                                + series->name() + "', but now filename '" + output_name_str
                                + "' is requested. Aborting.");
                        }
                    }
                    ::openPMD::Series& outputSeries = series.value();
                    ::openPMD::Iteration outputIteration = outputSeries.writeIterations()[currentStep];

                    outputIteration.setDt<scalar_X>(sim.scaledUnits.getStepSize());
                    scalar_X const time = scalar_X(currentStep) * sim.scaledUnits.getStepSize();
                    outputIteration.setTime(time);
                    outputIteration.setTimeUnitSI(sim.unit.time());

                    if(writePerRankBlocks)
                    {
                        ::openPMD::Mesh amplitude_mesh = outputIteration.meshes["Amplitude_distributed"];

                        setupDetectorMesh(amplitude_mesh, {"MPI", "detector direction index", "detector frequency index"});
                        amplitude_mesh.setUnitDimension(
                            std::map<::openPMD::UnitDimension, double>{
                                {::openPMD::UnitDimension::L, 2.0},
                                {::openPMD::UnitDimension::M, 1.0},
                                {::openPMD::UnitDimension::T, -1.0}});

                        ComplexFieldSum CalibrationAmplitude(1., 0., 0., 0., 0., 0.);
                        plasmasim::scalar_64 const factor
                            = CalibrationAmplitude.computeSpectralIntensity() * sim.unit.energyScale() * sim.unit.time();

                        int const N_scratchEntries = emission_sampling::num_freq_samples * parameters::num_observers;
                        std::vector<std::complex<scalar_64>> fallbackStorage;

                        ::openPMD::Datatype amplitude_datatype = ::openPMD::determineDatatype<std::complex<scalar_64>>();
                        auto communicator = Environment<spatialDims>::get().DomainDecomposer().getCommLink();
                        ::openPMD::Extent total_amplitude_extent
                            = {size_t(communicator.getSize()), parameters::num_observers, emission_sampling::num_freq_samples};
                        ::openPMD::Offset local_amplitude_offset = {size_t(communicator.getMpiRank()), 0, 0};
                        ::openPMD::Extent local_amplitude_extent
                            = {1, parameters::num_observers, emission_sampling::num_freq_samples};

                        auto sourceBuffer = farFieldEmission->getHostStore().data();

                        for(uint32_t componentIndex = 0; componentIndex < ComplexFieldSum::fieldComponentCount / 2; ++componentIndex)
                        {
                            constexpr char const* labels[] = {"x", "y", "z"};
                            std::string dir = labels[componentIndex];
                            amplitude_mesh[dir].setUnitSI(factor);
                            amplitude_mesh[dir].setPosition(std::vector<double>{0.0, 0.0, 0.0});
                            ::openPMD::Dataset amplitude_dataset = ::openPMD::Dataset(amplitude_datatype, total_amplitude_extent);
                            amplitude_mesh[dir].resetDataset(amplitude_dataset);

                            auto span = amplitude_mesh[dir]
                                            .storeChunk<std::complex<double>>(
                                                local_amplitude_offset,
                                                local_amplitude_extent,
                                                [&fallbackStorage](size_t numElements)
                                                {
                                                    fallbackStorage.resize(numElements);
                                                    return std::shared_ptr<std::complex<scalar_64>>{
                                                        fallbackStorage.data(),
                                                        [](auto const*) {}};
                                                })
                                            .currentBuffer();

                            auto const* sourceBuffer_complex
                                = reinterpret_cast<std::complex<plasmasim::scalar_64>*>(sourceBuffer);
                            for(uint32_t elementIndex = 0; elementIndex < N_scratchEntries; ++elementIndex)
                            {
                                span[elementIndex]
                                    = sourceBuffer_complex[componentIndex + (ComplexFieldSum::fieldComponentCount / 2) * elementIndex];
                            }
                            outputSeries.flush();
                        }
                    }

                    {
                        ::openPMD::Mesh amplitude_mesh = outputIteration.meshes[recordLabelIds::amplitudeRecordName(-1)];

                        setupDetectorMesh(amplitude_mesh, {"detector direction index", "detector frequency index", "None"});
                        amplitude_mesh.setUnitDimension(
                            std::map<::openPMD::UnitDimension, double>{
                                {::openPMD::UnitDimension::L, 2.0},
                                {::openPMD::UnitDimension::M, 1.0},
                                {::openPMD::UnitDimension::T, -1.0}});

                        ComplexFieldSum CalibrationAmplitude(1., 0., 0., 0., 0., 0.);
                        plasmasim::scalar_64 const factor
                            = CalibrationAmplitude.computeSpectralIntensity() * sim.unit.energyScale() * sim.unit.time();

                        int const N_scratchEntries = emission_sampling::num_freq_samples * parameters::num_observers;
                        std::vector<scalar_64> fallbackStorage;

                        ::openPMD::Datatype amplitude_datatype = ::openPMD::determineDatatype<scalar_64>();
                        ::openPMD::Extent amplitude_extent = {parameters::num_observers, emission_sampling::num_freq_samples, 1};
                        ::openPMD::Offset amplitude_offset = {0, 0, 0};

                        for(uint32_t componentIndex = 0; componentIndex < ComplexFieldSum::fieldComponentCount; ++componentIndex)
                        {
                            std::string dir = recordLabelIds::amplitudeRecordName(componentIndex);
                            amplitude_mesh[dir].setUnitSI(factor);
                            amplitude_mesh[dir].setPosition(std::vector<double>{0.0, 0.0, 0.0});
                            ::openPMD::Dataset amplitude_dataset = ::openPMD::Dataset(amplitude_datatype, amplitude_extent);
                            amplitude_mesh[dir].resetDataset(amplitude_dataset);

                            if(isRootRank)
                            {
                                auto span = amplitude_mesh[dir]
                                                .storeChunk<double>(
                                                    amplitude_offset,
                                                    amplitude_extent,
                                                    [&fallbackStorage](size_t numElements)
                                                    {
                                                        fallbackStorage.resize(numElements);
                                                        return std::shared_ptr<scalar_64>{
                                                            fallbackStorage.data(),
                                                            [](auto const*) {}};
                                                    })
                                                .currentBuffer();

                                for(uint32_t elementIndex = 0; elementIndex < N_scratchEntries; ++elementIndex)
                                {
                                    span[elementIndex] = reinterpret_cast<plasmasim::scalar_64*>(
                                        values.data())[componentIndex + ComplexFieldSum::fieldComponentCount * elementIndex];
                                }
                            }
                            outputSeries.flush();
                        }
                    }


                    ::openPMD::Mesh direction_mesh = outputIteration.meshes[recordLabelIds::directionRecordName(-1)];
                    setupDetectorMesh(direction_mesh, {"detector direction index", "None", "None"});
                    direction_mesh.setUnitDimension(std::map<::openPMD::UnitDimension, double>{});

                    {
                        std::vector<scalar_64> fallbackStorage;

                        ::openPMD::Datatype direction_datatype = ::openPMD::determineDatatype<scalar_64>();
                        ::openPMD::Extent direction_extent = {parameters::num_observers, 1, 1};
                        ::openPMD::Offset direction_offset = {0, 0, 0};

                        plasmasim::scalar_64 const directionScale = 1.0;

                        for(uint32_t directionComponent = 0; directionComponent < 3; ++directionComponent)
                        {
                            std::string dir = recordLabelIds::directionRecordName(directionComponent);
                            direction_mesh[dir].setUnitSI(directionScale);
                            direction_mesh[dir].setPosition(std::vector<double>{0.0, 0.0, 0.0});
                            ::openPMD::Dataset direction_dataset = ::openPMD::Dataset(direction_datatype, direction_extent);
                            direction_mesh[dir].resetDataset(direction_dataset);

                            if(isRootRank)
                            {
                                auto span = direction_mesh[dir]
                                                .storeChunk<double>(
                                                    direction_offset,
                                                    direction_extent,
                                                    [&fallbackStorage](size_t numElements)
                                                    {
                                                        fallbackStorage.resize(numElements);
                                                        return std::shared_ptr<scalar_64>{
                                                            fallbackStorage.data(),
                                                            [](auto const*) {}};
                                                    })
                                                .currentBuffer();

                                for(uint32_t elementIndex = 0u; elementIndex < parameters::num_observers; ++elementIndex)
                                {
                                    span[elementIndex] = reinterpret_cast<plasmasim::scalar_64*>(
                                        observerDirections.data())[directionComponent + 3u * elementIndex];
                                }
                            }

                            outputSeries.flush();
                        }
                    }



                    ::openPMD::Mesh spectrum_mesh = outputIteration.meshes[recordLabelIds::spectrumRecordName(-1)];
                    setupDetectorMesh(spectrum_mesh, {"None", "detector frequency index", "None"});
                    std::map<::openPMD::UnitDimension, double> const spectrum_unit_dimensions{
                        {::openPMD::UnitDimension::T, -1.0}};
                    spectrum_mesh.setUnitDimension(spectrum_unit_dimensions);

                    ::openPMD::MeshRecordComponent spectrum_component = spectrum_mesh[recordLabelIds::spectrumRecordName(0)];
                    plasmasim::scalar_64 const spectrumScale = 1.0 / sim.unit.time();
                    spectrum_component.setUnitSI(spectrumScale);
                    spectrum_component.setPosition(std::vector<double>{0.0, 0.0, 0.0});

                    ::openPMD::Datatype spectrum_datatype = ::openPMD::determineDatatype<scalar_64>();
                    ::openPMD::Extent spectrum_extent = {1, emission_sampling::num_freq_samples, 1};
                    ::openPMD::Dataset spectrum_dataset = ::openPMD::Dataset(spectrum_datatype, spectrum_extent);
                    spectrum_component.resetDataset(spectrum_dataset);

                    if(isRootRank)
                    {
                        ::openPMD::Offset spectrum_offset = {0, 0, 0};
                        spectrum_component.storeChunk(sampledFrequencies, spectrum_offset, spectrum_extent);
                    }

                    outputIteration.close();
                    outputSeries.flush();
                }

                void loadRestartAmplitudes(
                    std::vector<ComplexFieldSum>& values,
                    std::string name,
                    int const stepDuration,
                    std::string const& extension)
                {
                    std::ostringstream filename;
                    filename << name << stepDuration << "_0_0_0" + extension;

                    if(!filesystemApi::exists(filename.str()))
                    {
                        log<radiationLog::RUN_STATE>(
                            "Radiation (%1%): restart file not found (%2%) - start with zero values")
                            % leavingSpecies % filename.str();
                    }
                    else
                    {
                        ::openPMD::Series outputSeries
                            = ::openPMD::Series(filename.str(), ::openPMD::Access::READ_ONLY);

                        int const N_scratchEntries = emission_sampling::num_freq_samples * parameters::num_observers;
                        std::vector<plasmasim::scalar_64> scratchBuffer(N_scratchEntries);

                        for(uint32_t componentIndex = 0; componentIndex < ComplexFieldSum::fieldComponentCount; ++componentIndex)
                        {
                            ::openPMD::MeshRecordComponent dataset
                                = outputSeries.iterations[stepDuration]
                                      .meshes[recordLabelIds::amplitudeRecordName(-1).c_str()][recordLabelIds::amplitudeRecordName(componentIndex).c_str()];
                            ::openPMD::Extent extent = dataset.getExtent();
                            ::openPMD::Offset offset(extent.size(), 0);

                            dataset.loadChunk(std::shared_ptr<double>{scratchBuffer.data(), [](auto const*) {}}, offset, extent);

                            outputSeries.flush();

                            for(uint32_t elementIndex = 0u; elementIndex < N_scratchEntries; ++elementIndex)
                            {
                                ((plasmasim::scalar_64*) values.data())[componentIndex + ComplexFieldSum::fieldComponentCount * elementIndex]
                                    = scratchBuffer[elementIndex];
                            }
                        }

                        outputSeries.iterations[stepDuration].close();

                        log<radiationLog::RUN_STATE>("Radiation (%1%): read farFieldEmission data from openPMD")
                            % leavingSpecies;
                    }
                }

                void writeAmplitudeText(ComplexFieldSum* values, std::string name)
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
                        for(unsigned int direction_index = 0; direction_index < parameters::num_observers;
                            ++direction_index)
                        {
                            for(unsigned spectrum_index = 0; spectrum_index < emission_sampling::num_freq_samples;
                                ++spectrum_index)
                            {
                                dumpFile << values[spectrum_index + direction_index * emission_sampling::num_freq_samples]
                                                   .computeSpectralIntensity()
                                               * sim.unit.energyScale() * sim.unit.time()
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

                template<uint32_t REGION>
                void accumulateParticleRadiation(uint32_t currentStep)
                {
                    this->currentStep = currentStep;

                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto particles = dc.get<SpeciesStorageType>(SpeciesStorageType::PageType::getName());

                    farFieldEmission::applyParticleFilter(particles, currentStep);

                    int const num_observers = parameters::num_observers;
                    auto const gridDim_observer = num_observers;


                    NdVector<spatialDims> partitionExtent(cellSetup->getCellLayout().coreExtentND());
                    uint32_t const slideCount = WindowSlider::sharedInstance().readSlidesDone(currentStep);
                    GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                    NdVector<spatialDims> globalOrigin(gridPartition.getLocalRegion().offset);
                    globalOrigin.y() += (partitionExtent.y() * slideCount);

                    ACCLIB_LOCKSTEP_KERNEL(ParticleRadiationKernel{})
                        .config(NdVector<2>(gridDim_observer, jobCount), *particles)(
                            particles->getDevicePtclBox(),

                            farFieldEmission->getDeviceStore().getAccessor(),
                            globalOrigin,
                            currentStep,
                            *cellSetup,
                            frequencyFunctor,
                            gridPartition.getGlobalRegion().size);

                    if(dumpInterval != 0 && currentStep % dumpInterval == 0)
                    {
                        transferDeviceDataToMaster();
                        writeAllOutputs(globalOrigin);

                        storedStepNumber = currentStep;

                        farFieldEmission->getDeviceStore().reset(false);
                    }
                }
            };

        }
    }

    namespace particles
    {
        namespace traits
        {
            template<typename T_ParticleGroup, typename T_AnySpecies>
            struct SpeciesSuitableForSolver<T_ParticleGroup, plugins::farFieldEmission::Radiation<T_AnySpecies>>
            {
                using PageType = typename T_ParticleGroup::PageType;

                using NeededIdentifiers = MakeList_t<position<>, weighting, momentum, momentumPrevious>;

                using SpeciesCarriesIdentifiers =
                    typename acclib::traits::CarriesIdentifiers<PageType, NeededIdentifiers>::type;

                using SpeciesCarriesMass = typename acclib::traits::FlagPresence<PageType, relativeMass<>>::type;

                using SpeciesCarriesCharge = typename acclib::traits::FlagPresence<PageType, relativeCharge<>>::type;

                using type = acclib::mp_and<SpeciesCarriesIdentifiers, SpeciesCarriesMass, SpeciesCarriesCharge>;
            };

        }
    }
}

CODE_REGISTER_SPECIES_PLUGIN(plasmasim::plugins::farFieldEmission::Radiation<boost::mpl::_1>);

#endif
