
#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/plugins/openPMD/openPMDWriter_iface.hpp"

#    include "plasmasim/defines.hpp"
#    include "plasmasim/fields/MagneticField.hpp"
#    include "plasmasim/fields/ElectricField.hpp"
#    include "plasmasim/fields/CurrentField.hpp"
#    include "plasmasim/fields/FieldScratch.hpp"
#    include "plasmasim/fields/sponge/pml/Field.hpp"
#    include "plasmasim/fields/sponge/pml/Pml.hpp"
#    include "plasmasim/particles/filter/filter.hpp"
#    include "plasmasim/particles/particleFieldDerivation/ChainedDerive.hpp"
#    include "plasmasim/particles/particleFieldDerivation/ProjectToGrid.hpp"
#    include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage.hpp"
#    include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#    include "plasmasim/plugins/PluginCatalog.hpp"
#    include "plasmasim/plugins/common/particleMeshDataFileSuffix.hpp"
#    include "plasmasim/plugins/common/particleMeshDataDefinitions_iface.hpp"
#    include "plasmasim/plugins/common/particleMeshDataVersion_iface.hpp"
#    include "plasmasim/plugins/common/particleMeshDataMetaWriter.hpp"
#    include "plasmasim/plugins/misc/ComponentLabels.hpp"
#    include "plasmasim/plugins/misc/SpeciesWithFilter.hpp"
#    include "plasmasim/plugins/misc/misc.hpp"
#    include "plasmasim/plugins/multi/IVariantFactory.hpp"
#    include "plasmasim/plugins/multi/Master.hpp"
#    include "plasmasim/plugins/multi/Option.hpp"
#    include "plasmasim/plugins/openPMD/Json.hpp"
#    include "plasmasim/plugins/openPMD/RankScalars.hpp"
#    include "plasmasim/plugins/openPMD/Parameters.hpp"
#    include "plasmasim/plugins/openPMD/SpeciesWriter.hpp"
#    include "plasmasim/plugins/openPMD/restart/RestartSpeciesLoader.hpp"
#    include "plasmasim/plugins/openPMD/restart/CheckpointFieldReader.hpp"
#    include "plasmasim/plugins/openPMD/toml.hpp"
#    include "plasmasim/plugins/output/IOutputBackend.hpp"
#    include "plasmasim/plugins/output/param.hpp"
#    include "plasmasim/simulation/control/WindowSlider.hpp"
#    include "plasmasim/simulation/stage/AmbientFieldStage.hpp"
#    include "plasmasim/traits/IsFieldLimitedToDomain.hpp"
#    include "plasmasim/traits/IsFieldWriteOptional.hpp"
#    include "plasmasim/dimless/checkpoints_scaled.hpp"

#    include <acclib/Environment.hpp>
#    include <acclib/assert.hpp>
#    include <acclib/communication/comm_shared_defs.hpp>
#    include <acclib/dataHandling/DatasetRegistry.hpp>
#    include <acclib/dimensions/ExtentLayout.hpp>
#    include <acclib/filesystem.hpp>
#    include <acclib/mappings/simulation/Filesystem.hpp>
#    include <acclib/mappings/simulation/DomainDecomposer.hpp>
#    include <acclib/mappings/simulation/GridPartition.hpp>
#    include <acclib/math/Vector.hpp>
#    include <acclib/meta/ListCrossProduct.hpp>
#    include <acclib/mpi/MPISubgroupReducer.hpp>
#    include <acclib/mpi/reductionStrategies/Reduce.hpp>
#    include <acclib/particles/IdAllocator.hpp>
#    include <acclib/particles/page_types.hpp>
#    include <acclib/particles/memory/buffers/HeapMirrorBuffer.hpp>
#    include <acclib/particles/operations/ParticleTally.hpp>
#    include <acclib/moduleSystem/ModuleConnector.hpp>
#    include <acclib/moduleSystem/parseSlice.hpp>
#    include <acclib/runControl/StopWatch.hpp>
#    include <acclib/static_assert.hpp>

#    include <boost/mpl/placeholders.hpp>

#    include <tuple>

#    include <openPMD/auxiliary/StringManip.hpp>
#    include <openPMD/auxiliary/Variant.hpp>
#    include <openPMD/openPMD.hpp>

#    if !defined(_WIN32)
#        include <unistd.h>
#    endif

#    include <algorithm>
#    include <cstdint>
#    include <cstdlib>
#    include <exception>
#    include <iostream>
#    include <limits>
#    include <list>
#    include <optional>
#    include <sstream>
#    include <string>
#    include <vector>

#    include <pthread.h>

namespace plasmasim
{
    namespace openPMD
    {
        using namespace acclib;


        namespace po = boost::program_options;

        template<unsigned DIM>
        ::openPMD::RecordComponent& WriterThreadState::setupRecordDataset(
            ::openPMD::RecordComponent& recordComponent,
            ::openPMD::Datatype datatype,
            acclib::math::UInt64<DIM> const& globalDimensions)
        {
            std::vector<uint64_t> v = toStdVector(globalDimensions);
            ::openPMD::Dataset dataset{datatype, std::move(v)};
            recordComponent.resetDataset(std::move(dataset));
            return recordComponent;
        }

        template<typename T_ArrayLike, typename T_OutputVector>
        T_OutputVector toStdVector(T_ArrayLike const& v)
        {
            using __T_Vec = typename std::remove_reference<T_ArrayLike>::type;
            constexpr auto dim = __T_Vec::dim;
            T_OutputVector res(dim);
            for(unsigned i = 0; i < dim; ++i)
            {
                res[dim - i - 1] = v[i];
            }
            return res;
        }

        inline ::openPMD::Series& WriterThreadState::openOutputSeries(::openPMD::Access at)
        {
            if(!activeSeries)
            {
                std::string composedFileName = fileName + fileMidPart + "." + fileFormatTag;
                log<codeLog::FILE_IO>("openPMD: open file: %1%") % composedFileName;
                eventHub::currentTransactionEvent().awaitTaskDone();
                activeSeries = std::make_unique<::openPMD::Series>(
                    composedFileName,
                    at,
                    communicator,
                    at == ::openPMD::Access::READ_ONLY ? restartBackendJsonText : finalBackendOptions.value());
                if(activeSeries->backend() == "MPI_ADIOS1")
                {
                    throw std::runtime_error(R"END(
Using ADIOS1 through PlasmaSim's openPMD plugin is not supported.
Please use the openPMD plugin with another backend, such as ADIOS2.
In case your openPMD API supports both ADIOS1 and ADIOS2,
make sure that environment variable OPENPMD_BINARY_BACKEND_ENV is not set to ADIOS1.
                )END");
                }
                if(at == ::openPMD::Access::CREATE || at == ::openPMD::Access::APPEND)
                {
                    activeSeries->setMeshesPath(FIELD_GROUP_PATH);
                    activeSeries->setParticlesPath(SPECIES_GROUP_PATH);
                }
                log<codeLog::FILE_IO>("openPMD: successfully opened file: %1%") % composedFileName;
                return *activeSeries;
            }
            else
            {
                throw std::runtime_error(
                    "openPMD: Tried opening a Series while old Series was still "
                    "active");
            }
        }

        inline void WriterThreadState::releaseSeries()
        {
            if(activeSeries)
            {
                log<codeLog::FILE_IO>("openPMD: close file: %1%") % fileName;
                activeSeries.reset();
                MPI_Barrier(this->communicator);
                log<codeLog::FILE_IO>("openPMD: successfully closed file: %1%") % fileName;
            }
            else
            {
                throw std::runtime_error("openPMD: Tried closing a Series that was not active");
            }
        }

        struct Help : public plugins::multi::IVariantFactory
        {
            std::shared_ptr<plugins::multi::IVariant> create(
                std::shared_ptr<IVariantFactory>& help,
                size_t const id,
                TilingDesc* cellSetup) override;

            plugins::multi::Option<std::string> triggerInterval = {"period", "enable openPMD IO [for each n-th step]"};
            plugins::multi::Option<std::string> range
                = {"range", "define the output range in cells for each dimension e.g. 1:10,:,42:", ":,:,:"};

            plugins::multi::Option<std::string> source = {"source", "data sources: ", "species_all, fields_all"};

            plugins::multi::Option<std::string> retiredTomlOption = {"toml", "Option renamed as .sourceConfigOption"};
            plugins::multi::Option<std::string> sourceConfigOption
                = {"sourceConfigOption", "specify plugin configuration and dynamic data sources via TOML"};

            std::vector<std::string> permittedSourceNames = {"species_all", "fields_all"};

            plugins::multi::Option<std::string> fileName = {"file", "openPMD file basename", "simData"};

            plugins::multi::Option<std::string> extensionOption
                = {"ext",
                   "openPMD filename extension. This controls the"
                   "backend drawn by the openPMD API. Available extensions: ["
                       + openPMD::describeExtensionList() + "]",
                   openPMD::selectFileSuffix().c_str()};

            plugins::multi::Option<std::string> infixOption
                = {"infix",
                   "openPMD filename infix (use to pluck file- or group-based "
                   "layout in openPMD)\nSet to NULL to keep empty (e.g. to pluck"
                   " group-based iteration layout). Parameter will be ignored"
                   " if a streaming backend is detected in 'ext' parameter and"
                   " an empty string will be assumed instead.",
                   "_%06T"};

            plugins::multi::Option<std::string> retiredJsonOption = {"json", "Option renamed as .backendConfig"};

            plugins::multi::Option<std::string> backendConfig
                = {"backendConfig",
                   "advanced (backend) configuration for openPMD in JSON format (used when writing)",
                   "{}"};

            plugins::multi::Option<std::string> retiredRestartJsonOption
                = {"jsonRestart", "Option renamed as .restartBackendOptions", "REMOVED"};

            plugins::multi::Option<std::string> restartBackendOptions
                = {"restartBackendOptions",
                   "advanced (backend) configuration for openPMD in JSON format (used when reading from a checkpoint)",
                   R"({"defer_iteration_parsing": true})"};

            plugins::multi::Option<std::string> particleStagingMode
                = {"particleStagingMode",
                   "Strategy for preparation of particle data ('doubleBuffer' or "
                   "'mappedMemory'). Aliases 'adios' and 'hdf5' may be used "
                   "respectively.",
                   "doubleBuffer"};

            plugins::multi::Option<size_t> particleBufferMiB
                = {"particleBufferMiB",
                   "KinematicSnapshot data will be written in chunks of the given size. unit: MiB",
                   1024llu * 10llu};

            plugins::multi::Option<std::string> fileOpenMode
                = {"fileOpenMode", "openPMD Access mode for creating output: [create|append]", "create"};

            plugins::multi::Option<bool> initOnDemand
                = {"initOnDemand",
                   "Only initialize the openPMD plugin when it is first executed instead of at simulation startup. "
                   "This defers opening the output Series (and thereby the validation of the backend configuration) "
                   "to the first run and can avoid hangups when the file system is not ready at startup. "
                   "Configuration parsing and validation still happen at simulation startup. "
                   "Set to false to open the output Series already at simulation startup.",
                   true};

            plugins::multi::Option<int64_t> blankDumpStep
                = {"blankDumpStep",
                   "Run the complete plugin once at the given time step without writing any mesh or particle data, "
                   "creating only the openPMD Iteration. The step will be written as an empty step, regardless if it "
                   "is covered in the output period or not. Useful for early verification the IO has "
                   "been correctly configured, disabled by default. If the instance does not self-register "
                   "(savedSteps), the step has to be additionally included in the checkpointer period, else this "
                   "parameter will be ignored.",
                   -1};
            enum class ParamCheckpointScope
            {
                Always,
                PlainDumpOnly,
                CheckpointOnly
            };

            struct IParamSpec
            {
                std::optional<std::string> configKeyPath;
                ParamCheckpointScope checkpointScope;
                std::optional<std::function<std::string()>> extraDescription;

                IParamSpec(
                    std::optional<std::string> tomlKey_in,
                    ParamCheckpointScope checkpointScope_in = ParamCheckpointScope::Always,
                    std::optional<std::function<std::string()>> descriptionGetter_in = std::nullopt)
                    : configKeyPath{std::move(tomlKey_in)}
                    , checkpointScope{std::move(checkpointScope_in)}
                    , extraDescription{std::move(descriptionGetter_in)}
                {
                }

                virtual auto exportTomlSpec() const -> std::optional<std::unique_ptr<toml::ITomlOptionBinding>> = 0;
                virtual void declareOptions(
                    boost::program_options::options_description& desc,
                    std::string const& prefix,
                    std::string const& extraDescription)
                    = 0;
                virtual auto paramValueCount() const -> size_t = 0;
                virtual auto paramKeyName() const -> std::string = 0;
                virtual void loadOptionValue(size_t id, WriterSettings&) = 0;
                virtual void initDefaults(WriterSettings&) = 0;
                virtual auto isParamUnset(size_t id) const -> bool = 0;

                virtual ~IParamSpec() = default;
            };

            template<typename TargetType>
            struct Parameter : IParamSpec
            {
                plugins::multi::Option<TargetType>* cliOption;
                std::optional<TargetType WriterSettings::*> configMemberPtr;

                Parameter(
                    plugins::multi::Option<TargetType>* cliOption_in,
                    std::optional<std::string> tomlKey_in,
                    std::optional<TargetType WriterSettings::*> configMemberPtr_in,
                    ParamCheckpointScope checkpointScope_in = ParamCheckpointScope::Always,
                    std::optional<std::function<std::string()>> descriptionGetter_in = std::nullopt)
                    : IParamSpec(std::move(tomlKey_in), checkpointScope_in, std::move(descriptionGetter_in))
                    , cliOption{std::move(cliOption_in)}
                    , configMemberPtr{std::move(configMemberPtr_in)}
                {
                }

                auto exportTomlSpec() const -> std::optional<std::unique_ptr<toml::ITomlOptionBinding>>
                {
                    if(!configKeyPath.has_value() || !configMemberPtr.has_value())
                    {
                        return std::nullopt;
                    }
                    return {toml::makeTomlOption<TargetType>(*configKeyPath, *configMemberPtr)};
                }

                void declareOptions(
                    boost::program_options::options_description& desc,
                    std::string const& prefix,
                    std::string const& extraDescription)
                {
                    cliOption->declareOptions(desc, prefix, extraDescription);
                }

                auto paramValueCount() const -> size_t override
                {
                    return cliOption->size();
                }

                auto paramKeyName() const -> std::string override
                {
                    return cliOption->getName();
                }

                void loadOptionValue(size_t id, WriterSettings& res) override
                {
                    if(!configMemberPtr.has_value())
                    {
                        return;
                    }
                    else if(cliOption->optionIsSet(id))
                    {
                        res.** configMemberPtr = cliOption->get(id);
                    }
                    else if(cliOption->hasFallback())
                    {
                        res.** configMemberPtr = cliOption->getDefault();
                    }
                    else
                    {
                        throw std::runtime_error(
                            "[openPMD plugin] Command line parameter '" + cliOption->getName()
                            + "' has no default value specified and no user-specified option was passed.");
                    }
                }

                void initDefaults(WriterSettings& settingsWithDefaults) override
                {
                    if(!configMemberPtr.has_value() || !configKeyPath.has_value())
                    {
                        return;
                    }
                    if(!cliOption->hasFallback())
                    {
                        throw std::runtime_error(
                            "[openPMD plugin] Internal error: Could not initialize sourceConfigOption param "
                            "'"
                            + *configKeyPath
                            + "' with a default value because it was not specified internally. This is a bug.");
                    }
                    settingsWithDefaults.** configMemberPtr = cliOption->getDefault();
                }

                auto isParamUnset(size_t id) const -> bool override
                {
                    if constexpr(std::is_same_v<TargetType, std::string>)
                    {
                        return !cliOption->optionIsSet(id) || cliOption->get(id).empty();
                    }
                    else
                    {
                        return !cliOption->optionIsSet(id);
                    }
                }

                ~Parameter() override = default;
            };

            template<typename InputValueType = std::string, typename... Args>
            auto makeParamSpec(Args&&... args) -> std::unique_ptr<IParamSpec>
            {
                return std::unique_ptr<IParamSpec>(new Parameter<InputValueType>{std::forward<Args>(args)...});
            }

            template<typename ResultItemType, typename... Args>
            auto collect_move_only(Args&&... args) -> std::vector<ResultItemType>
            {
                std::vector<ResultItemType> res;
                res.reserve(sizeof...(args));
                (res.push_back(std::forward<Args>(args)), ...);
                return res;
            }

            std::vector<std::unique_ptr<IParamSpec>> parameters
                = collect_move_only<std::unique_ptr<IParamSpec>>(
                    makeParamSpec(
                        &source,
                        std::nullopt,
                        std::nullopt,
                        ParamCheckpointScope::PlainDumpOnly,
                        [this]()
                        {
                            meta::IndexSweep<AllSuitableSpeciesSources, plugins::misc::FilterNameCollector<boost::mpl::_1>>
                                suitableSpeciesNameCollector;
                            suitableSpeciesNameCollector(permittedSourceNames);

                            meta::IndexSweep<AllFieldDataSources, plugins::misc::FilterNameCollector<boost::mpl::_1>>
                                fieldNameCollector;
                            fieldNameCollector(permittedSourceNames);

                            meta::IndexSweep<AllSpeciesList, plugins::misc::SpeciesNameCollector<boost::mpl::_1>>
                                speciesNameCollector;
                            speciesNameCollector(permittedSourceNames);

                            std::string joinedSourceNames
                                = plugins::misc::joinWithSeparator(permittedSourceNames, ", ");
                            return std::string("[") + joinedSourceNames + "]";
                        }),
                    makeParamSpec(&fileName, "file", &WriterSettings::fileName, ParamCheckpointScope::PlainDumpOnly),
                    makeParamSpec(&extensionOption, "ext", &WriterSettings::fileFormatTag),
                    makeParamSpec(&infixOption, "infix", &WriterSettings::fileMidPart),
                    makeParamSpec(&retiredJsonOption, std::nullopt, std::nullopt),
                    makeParamSpec(&backendConfig, "backend_config", &WriterSettings::backendJsonText),
                    makeParamSpec(
                        &particleStagingMode,
                        "data_preparation_strategy",
                        &WriterSettings::prepStrategyText),
                    makeParamSpec(&range, "range", &WriterSettings::outputRangeText, ParamCheckpointScope::PlainDumpOnly),
                    makeParamSpec(
                        &retiredRestartJsonOption,
                        std::nullopt,
                        std::nullopt,
                        ParamCheckpointScope::CheckpointOnly),
                    makeParamSpec(
                        &restartBackendOptions,
                        std::nullopt,
                        &WriterSettings::restartBackendJsonText,
                        ParamCheckpointScope::CheckpointOnly),
                    makeParamSpec<size_t>(
                        &particleBufferMiB,
                        "particleBufferMiB",
                        &WriterSettings::particleBufferMiB),
                    makeParamSpec(&fileOpenMode, "write_mode", &WriterSettings::accessModeText),
                    makeParamSpec<bool>(&initOnDemand, "late_init", &WriterSettings::initOnDemand),
                    makeParamSpec<int64_t>(
                        &blankDumpStep,
                        "empty_output_iteration_at",
                        &WriterSettings::blankDumpStep));

            std::vector<std::unique_ptr<toml::ITomlOptionBinding>> collectTomlSpecs()
            {
                std::vector<std::unique_ptr<toml::ITomlOptionBinding>> res;
                for(auto const& param : parameters)
                {
                    if(auto tomlSpec = param->exportTomlSpec(); tomlSpec.has_value())
                    {
                        res.emplace_back(std::move(*tomlSpec));
                    }
                }
                return res;
            }

            bool autoEnroll = false;

            std::map<size_t, toml::SourceSchedule> sourcesById;

            template<typename T_PairVector>
            using SpeciesFilterOf = plugins::misc::SpeciesWithFilter<
                acclib::mp_at<T_PairVector, acclib::mp_int<0>>,
                acclib::mp_at<T_PairVector, acclib::mp_int<1>>>;

            using AllParticleFilterPairs
                = acclib::ListCrossProduct<SavedParticleList, particles::filter::ParticleFilterSet>;

            using SpeciesFilterTypes = acclib::mp_transform<SpeciesFilterOf, AllParticleFilterPairs>;

        public:
            using AllSuitableSpeciesSources
                = acclib::mp_copy_if<SpeciesFilterTypes, plugins::misc::filterEligibility::IsSuitable>;

            using AllFieldDataSources = SavedFieldList;

            void declareOptions(
                boost::program_options::options_description& desc,
                std::string const& parentPrefix = std::string{}) override
            {
                triggerInterval.declareOptions(desc, parentPrefix + prefix);
                sourceConfigOption.declareOptions(desc, parentPrefix + prefix);
                retiredTomlOption.declareOptions(desc, parentPrefix + prefix);

                for(auto const& param : parameters)
                {
                    if(param->checkpointScope == ParamCheckpointScope::PlainDumpOnly)
                    {
                        std::string extraDescription
                            = param->extraDescription.has_value() ? (*param->extraDescription)() : "";
                        param->declareOptions(desc, parentPrefix + prefix, extraDescription);
                    }
                }

                autoEnroll = true;
                expandOptions(desc, "");
            }

            void expandOptions(
                boost::program_options::options_description& desc,
                std::string const& parentPrefix = std::string{}) override
            {
                for(auto const& param : parameters)
                {
                    switch(param->checkpointScope)
                    {
                    case ParamCheckpointScope::PlainDumpOnly:
                        break;
                    case ParamCheckpointScope::CheckpointOnly:
                        if(autoEnroll)
                        {
                            break;
                        }
                        else
                        {
                            [[fallthrough]];
                        }
                    case ParamCheckpointScope::Always:
                        {
                            std::string extraDescription
                                = param->extraDescription.has_value() ? (*param->extraDescription)() : "";
                            param->declareOptions(desc, parentPrefix + prefix, extraDescription);
                        }
                    }
                }
            }

            void checkOptionValues() override
            {
                if(autoEnroll)
                {
                    if(!retiredTomlOption.empty())
                    {
                        throw std::runtime_error(
                            "Command line option openPMD.toml was renamed as openPMD.sourceConfigOption.");
                    }

                    if(sourceConfigOption.empty() && triggerInterval.empty())
                        throw std::runtime_error(
                            name + ": Either parameter .sourceConfigOption XOR parameter .period must be defined.");

                    for(auto const& rawSourceString : source)
                    {
                        auto requestedSourceNames
                            = plugins::misc::splitString(plugins::misc::stripBlanks(rawSourceString));

                        for(auto const& f : requestedSourceNames)
                        {
                            if(!plugins::misc::hasElement(permittedSourceNames, f))
                            {
                                throw std::runtime_error(name + ": unknown data source '" + f + "'");
                            }
                        }
                    }
                }
            }

            size_t countInstances() const override
            {
                if(autoEnroll)
                {
                    auto res = std::max({sourceConfigOption.size(), triggerInterval.size(), retiredTomlOption.size()});
                    if(res == 0)
                    {
                        for(auto const& parameter : parameters)
                        {
                            if(parameter->paramValueCount() > 0)
                            {
                                throw std::runtime_error(
                                    "[openPMD plugin] Parameter '" + parameter->paramKeyName()
                                    + "' was defined, But neither 'period' nor 'sourceConfigOption' was.");
                            }
                        }
                    }
                    return res;
                }
                else
                    return 1;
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

            std::string const name = "fileOutputBackend";
            std::string const description = "dump simulation data with openPMD";
            std::string const prefix = "openPMD";

            std::vector<std::string> activeSourceNames(uint32_t currentStep, size_t id)
            {
                if(auto it = sourcesById.find(id); it != sourcesById.end())
                {
                    return it->second.activeSourceNames(currentStep);
                }
                else
                {
                    std::string rawSourceString = source.get(id);
                    return plugins::misc::splitString(plugins::misc::stripBlanks(rawSourceString));
                }
            }

            static std::string addBlankIteration(std::string const& period, int64_t const blankIterationStep)
            {
                if(blankIterationStep < 0)
                    return period;
                std::string const step = std::to_string(blankIterationStep);
                std::string const slice = step + ":" + step + ":1";
                return period.empty() ? slice : period + "," + slice;
            }

            WriterSettings resolveSettings(size_t id)
            {
                if(auto it = sourcesById.find(id); it != sourcesById.end())
                {
                    return it->second.pluginOptions;
                }
                else
                {
                    WriterSettings res;
                    for(auto const& param : parameters)
                    {
                        param->loadOptionValue(id, res);
                    }
                    return res;
                }
            }
        };

        inline void WriterThreadState::loadFromConfig(
            Help& help,
            size_t id,
            std::optional<uint32_t> currentStep,
            std::string const& dir,
            std::optional<std::string> file)
        {
            *static_cast<WriterSettings*>(this) = help.resolveSettings(id);

            if(file.has_value())
            {
                fileName = file.value();
            }

            if(fileMidPart == "NULL" || fileFormatTag == "sst")
            {
                fileMidPart = "";
            }

            fileName = filesystemApi::path(fileName).has_root_path() ? fileName : dir + "/" + fileName;
            log<codeLog::FILE_IO>("openPMD: setting file pattern: %1%%2%.%3%") % fileName % fileMidPart
                % fileFormatTag;

            if(!help.retiredJsonOption.empty())
            {
                throw std::runtime_error("Command line option openPMD.json was renamed as openPMD.backendConfig.");
            }
            if(!finalBackendOptions.has_value())
            {
                eventHub::currentTransactionEvent().awaitTaskDone();
                finalBackendOptions.emplace(mergeJsonConfig(backendJsonText, communicator));
            }

            log<codeLog::FILE_IO>("openPMD: global JSON config: %1%") % *finalBackendOptions;
            if(!help.retiredRestartJsonOption.empty())
            {
                throw std::runtime_error(
                    "Command line option openPMD.jsonRestart was renamed as openPMD.restartBackendOptions.");
            }
            log<codeLog::FILE_IO>("openPMD: global JSON restart config: %1%") % restartBackendJsonText;

            {
                if(prepStrategyText == "adios" || prepStrategyText == "doubleBuffer")
                {
                    strategy = SpeciesWriteMode::ADIOS;
                }
                else if(prepStrategyText == "hdf5" || prepStrategyText == "mappedMemory")
                {
                    strategy = SpeciesWriteMode::HDF5;
                }
                else
                {
                    std::cerr << "Passed particleStagingMode for openPMD"
                                 " plugin is invalid."
                              << std::endl;
                }
            }

            std::transform(
                accessModeText.begin(),
                accessModeText.end(),
                accessModeText.begin(),
                [](unsigned char c) { return std::tolower(c); });
            if(accessModeText == "create")
            {
                fileOpenMode = ::openPMD::Access::CREATE;
            }
            else if(accessModeText == "append")
            {
                fileOpenMode = ::openPMD::Access::APPEND;
            }
            else
            {
                throw std::runtime_error(
                    "Wrong write access mode specified: '" + accessModeText + "'. Draw either [create|append].");
            }

            if(currentStep.has_value())
            {
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                auto outputWindowAtStep = WindowSlider::sharedInstance().computeWindow(*currentStep);
                window = plugins::misc::clipWindowToRange(gridPartition, outputWindowAtStep, outputRangeText);
            }
        }

        class fileOutputBackend : public IOutputBackend
        {
        public:
            static std::shared_ptr<plugins::multi::IVariantFactory> buildHelp()
            {
                return std::shared_ptr<plugins::multi::IVariantFactory>(new Help{});
            }

        private:
            template<typename T_GridQuantity>
            static constexpr bool isPmlSlabPart = std::is_same_v<T_GridQuantity, fields::sponge::pml::ElectricField>
                                                   || std::is_same_v<T_GridQuantity, fields::sponge::pml::MagneticField>;

            static std::string pmlSlabFieldName(std::string const& baseFieldName, uint32_t const slabIndex)
            {
                auto const slabTag = [&]()
                {
                    switch(slabIndex)
                    {
                    case 0u:
                        return "_xneg";
                    case 1u:
                        return "_xpos";
                    case 2u:
                        return "_yneg";
                    case 3u:
                        return "_ypos";
                    case 4u:
                        if constexpr(spatialDims == AXES3)
                            return "_zneg";
                        break;
                    case 5u:
                        if constexpr(spatialDims == AXES3)
                            return "_zpos";
                        break;
                    default:
                        break;
                    }
                    throw std::runtime_error("Invalid PML pmlLayer index for naming: " + std::to_string(slabIndex));
                }();
                return baseFieldName + slabTag;
            }

            template<typename UnitScalarType>
            static std::vector<scalar_64> buildUnitVector(UnitScalarType unit, uint32_t fieldComponentCount)
            {
                std::vector<scalar_64> tmp(fieldComponentCount);
                for(uint32_t i = 0; i < fieldComponentCount; ++i)
                    tmp[i] = unit[i];
                return tmp;
            }

            template<typename T_Buffer>
            static auto getHostView(T_Buffer& buffer) -> decltype(buffer.getHostView())
            {
                return buffer.getHostView();
            }

            template<typename T_Buffer>
            static auto getHostView(T_Buffer& buffer) -> decltype(buffer.getHostStore().getAccessor())
            {
                return buffer.getHostStore().getAccessor();
            }

            template<typename T_GridQuantity>
            struct FieldDataExtractor
            {
            private:
                using ValueType = typename T_GridQuantity::ValueType;
                using ScalarElementType =
                    typename acclib::traits::ComponentElementType<ValueType>::type;
                using UnitScalarType = typename T_GridQuantity::SiUnitVector;

            public:
                static std::vector<scalar_64> getSiUnit()
                {
                    UnitScalarType unit = T_GridQuantity::getSiUnit();
                    return buildUnitVector(unit, T_GridQuantity::fieldComponentCount);
                }

                HOST_INLINE void operator()(WriterThreadState* params, uint32_t const currentStep)
                {
                    DatasetRegistry& dc = Environment<spatialDims>::get().DatasetRegistry();

                    if(traits::IsFieldWriteOptional<T_GridQuantity>::value && !dc.isMarkedToDrop(T_GridQuantity::getName()))
                        return;
                    auto field = dc.get<T_GridQuantity>(T_GridQuantity::getName());
                    field->synchronize();
                    bool const isDomainLimited = traits::IsFieldLimitedToDomain<T_GridQuantity>::value;

                    traits::FieldStagger<fields::StaggeredCell, T_GridQuantity> const staggerPos;

                    std::vector<std::vector<scalar_X>> inCellOffsets;
                    for(uint32_t n = 0; n < T_GridQuantity::fieldComponentCount; ++n)
                    {
                        std::vector<scalar_X> inCellComponentPos;
                        for(uint32_t d = 0; d < spatialDims; ++d)
                            inCellComponentPos.push_back(staggerPos()[n][d]);
                        inCellOffsets.push_back(inCellComponentPos);
                    }

                    scalar_X const timeOffset = 0.0;

                    if constexpr(isPmlSlabPart<T_GridQuantity>)
                    {
                        auto const& gridPartition = Environment<spatialDims>::get().GridPartition();
                        auto const ownedDomain = gridPartition.getLocalRegion();
                        auto const whole_domain = gridPartition.getGlobalRegion();
                        for(uint32_t slabIndex = 0u; slabIndex < T_GridQuantity::getSlabCount(); ++slabIndex)
                        {
                            auto const slabStartIdx = field->getSlabStart(slabIndex);
                            auto const slabViewStart = field->getSlabViewStart(slabIndex);
                            auto const slabViewExtent = field->getSlabViewExtent(slabIndex);
                            auto const slabDomainStart = ownedDomain.offset + slabViewStart;
                            auto const slabOriginInBuffer = field->getGridStorage(slabIndex).getCellLayout().guardExtentND()
                                                          + (slabViewStart - slabStartIdx);
                            fileOutputBackend::storeFieldRecord<ScalarElementType>(
                                params,
                                currentStep,
                                ComponentCountTrait<ValueType>::value,
                                pmlSlabFieldName(T_GridQuantity::getName(), slabIndex),
                                field->getGridStorage(slabIndex),
                                getSiUnit(),
                                T_GridQuantity::getSiDimension(),
                                inCellOffsets,
                                timeOffset,
                                isDomainLimited,
                                true,
                                slabDomainStart,
                                slabViewExtent,
                                whole_domain.size,
                                slabOriginInBuffer);
                        }
                    }
                    else
                    {
                        fileOutputBackend::storeFieldRecord<ScalarElementType>(
                            params,
                            currentStep,
                            ComponentCountTrait<ValueType>::value,
                            T_GridQuantity::getName(),
                            *field,
                            getSiUnit(),
                            T_GridQuantity::getSiDimension(),
                            std::move(inCellOffsets),
                            timeOffset,
                            isDomainLimited);
                    }
                }
            };

            template<typename FieldUpdater, typename Species, typename Filter>
            struct FieldDataExtractor<FieldScratchOperation<FieldUpdater, Species, Filter>>
            {
                ACCLIB_NO_NVCC_HDWARNING
                HOST_INLINE void operator()(WriterThreadState* tparam, uint32_t const currentStep)
                {
                    this->emitDerivedField(tparam, currentStep);
                }

            private:
                using UnitScalarType = typename FieldScratch::SiUnitVector;
                using ValueType = typename FieldScratch::ValueType;
                using ValueComponentTrait
                    = acclib::traits::ComponentElementType<ValueType>;
                using ScalarElementType = typename ValueComponentTrait::type;

                static std::vector<scalar_64> getSiUnit()
                {
                    UnitScalarType unit = FieldScratch::getSiUnit<FieldUpdater>();
                    uint32_t const components = ComponentCountTrait<ValueType>::value;
                    return buildUnitVector(unit, components);
                }

                static std::string getName()
                {
                    return FieldScratchOperation<FieldUpdater, Species, Filter>::getName();
                }

                HOST_INLINE void emitDerivedField(WriterThreadState* params, uint32_t const currentStep)
                {
                    params->m_timeMarks.now<std::chrono::milliseconds>("Begin write field " + getName());
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();


                    constexpr uint32_t minExtraSlots
                        = particles::particleFieldDerivation::ExtraSlotCount<FieldUpdater>::type::value;
                    ACCLIB_CASSERT_MSG(
                        _please_allocate_at_least_one_or_two_when_using_combined_attributes_FieldTmp_in_memory_param,
                        fieldScratchNumSlots >= 1u + minExtraSlots);
                    auto fieldScratch = dc.get<FieldScratch>(FieldScratch::getSimDataId(0));
                    auto event
                        = particles::particleFieldDerivation::ProjectToGrid<INNER + OUTER, FieldUpdater, Species, Filter>()(
                            *fieldScratch,
                            currentStep,
                            1u);
                    if(event.has_value())
                        eventHub::assignTransactionEvent(*event);
                    fieldScratch->getGridStorage().downloadToHost();

                    uint32_t const components = ComponentCountTrait<ValueType>::value;

                    traits::FieldStagger<typename fields::StaggeredCell, FieldScratch> const staggerPos;

                    std::vector<std::vector<scalar_X>> inCellOffsets;
                    std::vector<scalar_X> inCellComponentPos;
                    for(uint32_t d = 0; d < spatialDims; ++d)
                        inCellComponentPos.push_back(staggerPos()[0][d]);
                    inCellOffsets.push_back(inCellComponentPos);

                    scalar_X const timeOffset = 0.0;

                    eventHub::currentTransactionEvent().awaitTaskDone();
                    bool const isDomainLimited = traits::IsFieldLimitedToDomain<FieldScratch>::value;
                    fileOutputBackend::template storeFieldRecord<ScalarElementType>(
                        params,
                        currentStep,
                        components,
                        getName(),
                        *fieldScratch,
                        getSiUnit(),
                        FieldScratch::getSiDimension<FieldUpdater>(),
                        std::move(inCellOffsets),
                        timeOffset,
                        isDomainLimited,
                          false);
                }
            };

            HOST_INLINE void exportRngStates(WriterThreadState* params, uint32_t currentStep)
            {
                DatasetRegistry& dc = Environment<spatialDims>::get().DatasetRegistry();
                using PrngProvider = acclib::random::PrngProvider<spatialDims, random::Generator>;
                auto randomStateStore = dc.get<PrngProvider>(PrngProvider::getName());
                randomStateStore->synchronize();
                auto const name = randomStateStore->getName();

                ::openPMD::Iteration iteration = params->activeSeries->writeIterations()[currentStep];
                ::openPMD::Mesh mesh = iteration.meshes[name];

                auto const unitDimension = std::vector<scalar_64>(7, 0.0);
                auto const timeOffset = 0.0_X;
                setFieldAttributes(params, currentStep, unitDimension, timeOffset, mesh);

                auto numRandomStatesPerTile = NdVector<spatialDims>::create(1);
                numRandomStatesPerTile.x() = numPageSlots;
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                acclib::math::UInt64<spatialDims> localExtentDims{
                    gridPartition.getLocalRegion().size / TileCellSize::toRuntimeVector() * numRandomStatesPerTile};
                acclib::math::UInt64<spatialDims> localStartDims{
                    gridPartition.getLocalRegion().offset / TileCellSize::toRuntimeVector() * numRandomStatesPerTile};
                acclib::math::UInt64<spatialDims> globalExtentDims{
                    gridPartition.getGlobalRegion().size / TileCellSize::toRuntimeVector() * numRandomStatesPerTile};

                if(localExtentDims != precisionConvert<uint64_t>(randomStateStore->getSize()))
                    throw std::runtime_error("openPMD: RNG state can't be written due to not matching size");

                using ByteType = char;
                using ValueType = PrngProvider::Buffer::ValueType;
                localExtentDims[0] *= sizeof(ValueType);
                globalExtentDims[0] *= sizeof(ValueType);
                localStartDims[0] *= sizeof(ValueType);

                params->setupRecordDataset<spatialDims>(
                    mesh,
                    ::openPMD::determineDatatype<ByteType>(),
                    globalExtentDims);

                auto const inCellOffsets = std::vector<scalar_X>(spatialDims, 0.0_X);
                mesh.setPosition(inCellOffsets);
                auto const unit = 1.0_X;
                mesh.setUnitSI(unit);

                auto& buffer = randomStateStore->fetchRngStates();
                ValueType* nativePtr = buffer.getHostStore().data();
                ByteType* bytePtr = reinterpret_cast<ByteType*>(nativePtr);
                mesh.storeChunkRaw(bytePtr, toStdVector(localStartDims), toStdVector(localExtentDims));
                eventHub::currentTransactionEvent().awaitTaskDone();
                params->activeSeries->flush(FlushTargetConfig::Disk);
            }

            HOST_INLINE void restoreRngStatesImpl(WriterThreadState* params, uint32_t const restartIteration)
            {
                DatasetRegistry& dc = Environment<spatialDims>::get().DatasetRegistry();
                using PrngProvider = acclib::random::PrngProvider<spatialDims, random::Generator>;
                auto randomStateStore = dc.get<PrngProvider>(PrngProvider::getName());
                auto const name = randomStateStore->getName();

                ::openPMD::Iteration iteration = params->activeSeries->iterations[restartIteration].open();
                ::openPMD::Mesh mesh = iteration.meshes[name];

                auto numRandomStatesPerTile = NdVector<spatialDims>::create(1);
                numRandomStatesPerTile.x() = numPageSlots;

                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                using Index64Vec = acclib::math::UInt64<spatialDims>;
                Index64Vec localExtentDims{
                    gridPartition.getLocalRegion().size / TileCellSize::toRuntimeVector() * numRandomStatesPerTile};
                Index64Vec localStartDims{
                    gridPartition.getLocalRegion().offset / TileCellSize::toRuntimeVector() * numRandomStatesPerTile};

                if(localExtentDims != precisionConvert<uint64_t>(randomStateStore->getSize()))
                    throw std::runtime_error("openPMD: RNG state can't be loaded due to not matching size");

                using ByteType = char;
                using ValueType = PrngProvider::Buffer::ValueType;
                localExtentDims[0] *= sizeof(ValueType);
                localStartDims[0] *= sizeof(ValueType);

                auto& buffer = randomStateStore->fetchRngStates();
                ValueType* nativePtr = buffer.getHostStore().data();
                ByteType* bytePtr = reinterpret_cast<ByteType*>(nativePtr);
                mesh.loadChunkRaw(
                    bytePtr,
                    toStdVector<Index64Vec, ::openPMD::Offset>(localStartDims),
                    toStdVector<Index64Vec, ::openPMD::Extent>(localExtentDims));
                iteration.seriesFlush();
                randomStateStore->pushToDevice();
            }

            HOST_INLINE void restoreRngStates(WriterThreadState* params, uint32_t const restartIteration)
            {
                try
                {
                    restoreRngStatesImpl(&mThreadState, restartIteration);
                }
                catch(std::exception const& e)
                {
                    log<codeLog::FILE_IO>("openPMD: loading RNG states failed, they will be re-initialized "
                                              "instead. Original error:\n\t%1%")
                        % e.what();
                }
                catch(...)
                {
                    log<codeLog::FILE_IO>(
                        "openPMD: loading RNG states failed, they will be re-initialized instead");
                }
            }

            void refreshPmlViews(uint32_t const currentStep)
            {
                auto& sponge = fields::sponge::FieldEdgeDamping::get();
                if(sponge.getAbsorberKind() == fields::sponge::FieldEdgeDamping::Kind::Pml)
                {
                    auto& layerDamper = fields::sponge::AbsorberBase::getActiveBase(*m_cellLayout).asMatchedLayerImpl();
                    layerDamper.refreshSlabViews(scalar_X(currentStep));
                }
            }

        public:
            fileOutputBackend(std::shared_ptr<plugins::multi::IVariantFactory>& help, size_t const id, TilingDesc* cellSetup)
                : m_helpHandle(std::static_pointer_cast<Help>(help))
                , m_instanceId(id)
                , m_cellLayout(cellSetup)
                , dumpRootDir("openPMD")
                , lastSpeciesCopyStep(std::numeric_limits<uint32_t>::max())
            {
                DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();
                mpi_grid_pos = gc.getRankCoord();
                mpi_grid_size = gc.getDeviceCounts();

                eventHub::currentTransactionEvent().awaitTaskDone();
                mThreadState.communicator = MPI_COMM_NULL;
                REQUIRE_MPI_SUCCESS(MPI_Comm_dup(gc.getCommLink().getCartComm(), &(mThreadState.communicator)));

                if(m_helpHandle->autoEnroll)
                {
                    if(!m_helpHandle->retiredTomlOption.empty())
                    {
                        throw std::runtime_error(
                            "Command line option openPMD.toml was renamed as openPMD.sourceConfigOption.");
                    }

                    bool hasPluginConfig
                        = m_helpHandle->sourceConfigOption.optionIsSet(m_instanceId) && not m_helpHandle->sourceConfigOption.get(m_instanceId).empty();
                    bool hasNotifyPeriod
                        = m_helpHandle->triggerInterval.optionIsSet(m_instanceId) && not m_helpHandle->triggerInterval.get(m_instanceId).empty();
                    if(hasPluginConfig && not hasNotifyPeriod)
                    {
                        for(auto const& parameter : m_helpHandle->parameters)
                        {
                            if(!parameter->isParamUnset(m_instanceId))
                            {
                                throw std::runtime_error(
                                    "[openPMD plugin] If using parameter sourceConfigOption, no other parameter may be used "
                                    "(do not define '"
                                    + parameter->paramKeyName() + "').");
                            }
                        }

                        std::string const& sourceConfigOption = m_helpHandle->sourceConfigOption.get(id);

                        WriterSettings settingsWithDefaults;
                        for(auto const& parameter : m_helpHandle->parameters)
                        {
                            parameter->initDefaults(settingsWithDefaults);
                        }
                        auto [emplaced, was_inserted] = m_helpHandle->sourcesById.emplace(
                            std::piecewise_construct,
                            std::make_tuple(id),
                            std::make_tuple(
                                  m_helpHandle->sourceConfigOption.get(id),
                                  m_helpHandle->collectTomlSpecs(),
                                  m_helpHandle->permittedSourceNames,
                                  mThreadState.communicator,
                                  std::move(settingsWithDefaults)));
                        if(!was_inserted)
                        {
                            throw std::runtime_error(
                                "[openPMD plugin] Internal logic error: Tried parsing the same "
                                "plugin instance twice?");
                        }

                        Environment<>::get().ModuleConnector().setTriggerPeriod(
                            this,
                            m_helpHandle->addBlankIteration(
                                emplaced->second.periods(),
                                emplaced->second.pluginOptions.blankDumpStep));

                        if(gc.getRankInWorld() == 0)
                        {
                            acclib::Filesystem::get().makeSharedDirectory(dumpRootDir);
                        }
                    }
                    else if(not hasPluginConfig && hasNotifyPeriod)
                    {
                        std::string const& triggerInterval = m_helpHandle->triggerInterval.get(id);
                        Environment<>::get().ModuleConnector().setTriggerPeriod(
                            this,
                            m_helpHandle->addBlankIteration(triggerInterval, m_helpHandle->blankDumpStep.get(id)));

                        if(gc.getRankInWorld() == 0)
                        {
                            acclib::Filesystem::get().makeSharedDirectory(dumpRootDir);
                        }
                    }
                    else
                    {
                        throw std::runtime_error(
                            "[openPMD plugin] Either the notify period or the sourceConfigOption sources (TOML) must "
                            "be specified, but not both.");
                    }
                }
            }

            virtual ~fileOutputBackend()
            {
                if(mThreadState.communicator != MPI_COMM_NULL)
                {
                    eventHub::currentTransactionEvent().awaitTaskDone();
                    REQUIRE_MPI_SUCCESS_NO_EXCEPT(MPI_Comm_free(&(mThreadState.communicator)));
                }
            }

            void setupInstance(VariantKind instanceRole) override
            {
                eventHub::currentTransactionEvent().awaitTaskDone();

                std::visit(
                    ::openPMD::auxiliary::overloaded{
                        [&](RegularVariant const&)
                        {
                            mThreadState.loadFromConfig(*m_helpHandle, m_instanceId, std::nullopt, dumpRootDir);
                            if(mThreadState.initOnDemand)
                            {
                                return;
                            }
                            mThreadState.openOutputSeries(mThreadState.fileOpenMode);
                        },
                        [&](CheckpointVariant const& instance)
                        {
                            mThreadState
                                .loadFromConfig(*m_helpHandle, m_instanceId, std::nullopt, instance.directory, instance.filename);
                            if(mThreadState.initOnDemand)
                            {
                                return;
                            }
                            mThreadState.openOutputSeries(mThreadState.fileOpenMode);
                        }},
                    instanceRole);
            }

            void notify(uint32_t currentStep) override
            {
                assert(m_helpHandle->autoEnroll);

                eventHub::currentTransactionEvent().awaitTaskDone();

                mThreadState.loadFromConfig(*m_helpHandle, m_instanceId, currentStep, dumpRootDir);

                mThreadState.isRestartDump = false;
                writeSnapshot(currentStep);
            }

            void restart(uint32_t const restartIteration, std::string const& resumeFolder) override
            {
            }

            void checkpoint(uint32_t currentStep, std::string const& checkpointFolder) override
            {
            }

            void saveCheckpoint(
                uint32_t const currentStep,
                std::string const& checkpointFolder,
                std::string const& snapshotFilename) override
            {
                assert(!m_helpHandle->autoEnroll);

                eventHub::currentTransactionEvent().awaitTaskDone();

                mThreadState.isRestartDump = true;
                mThreadState.loadFromConfig(*m_helpHandle, m_instanceId, std::nullopt, checkpointFolder, snapshotFilename);

                mThreadState.window = WindowSlider::sharedInstance().makeDomainWindow(currentStep);
                refreshPmlViews(currentStep);

                writeSnapshot(currentStep);
            }

            void validateRestartIoVersion(std::unique_ptr<::openPMD::Series>& series) const
            {
                int fileMajorVersion = 0;
                int fileMinorVersion = 1;

                if(series->containsAttribute("plasmasimIOVersionMajor"))
                {
                    fileMajorVersion = series->getAttribute("plasmasimIOVersionMajor").get<int>();
                }
                else
                {
                    log<codeLog::FILE_IO>(
                        "openPMD: Restart from file without attribute 'plasmasimIOVersionMajor'.");
                }

                if(series->containsAttribute("plasmasimIOVersionMinor"))
                {
                    fileMinorVersion = series->getAttribute("plasmasimIOVersionMinor").get<int>();
                }
                else if(fileMajorVersion != 0)
                {
                    throw std::runtime_error(
                        "openPMD: Restart file openPMD series attribute 'plasmasimIOVersionMinor' is missing.");
                }

                std::string fileVersionText
                    = std::to_string(fileMajorVersion) + "." + std::to_string(fileMinorVersion);

                std::string plasmasimIoVersion
                    = std::to_string(plasmasimIOVersionMajor) + "." + std::to_string(plasmasimIOVersionMinor);

                log<codeLog::FILE_IO>("openPMD: Restart file IO version is %1% and PlasmaSim's version is %2%")
                    % fileVersionText % plasmasimIoVersion;

                if(plasmasimIOVersionMajor < fileMajorVersion)
                {
                    throw std::runtime_error(
                        std::string("openPMD: Restart file IO version ") + fileVersionText
                        + " is newer and incompatible to the current supported file format version "
                        + plasmasimIoVersion + ".");
                }

                if(minReadableIOMajor > fileMajorVersion)
                {
                    throw std::runtime_error(
                        std::string("openPMD: Restart file IO version ") + fileVersionText
                        + " is older and incompatible to the current supported file format version "
                        + plasmasimIoVersion + ".");
                }
            }

            void restoreSimState(
                uint32_t const restartIteration,
                std::string const& resumeFolder,
                std::string const& fixedRestartFile,
                uint32_t const restoreChunkSize) override
            {
                assert(!m_helpHandle->autoEnroll);

                mThreadState.loadFromConfig(*m_helpHandle, m_instanceId, std::nullopt, resumeFolder, fixedRestartFile);

                mThreadState.cellSetup = m_cellLayout;

                mThreadState.openOutputSeries(::openPMD::Access::READ_ONLY);

                validateRestartIoVersion(mThreadState.activeSeries);

                ::openPMD::Iteration iteration = mThreadState.activeSeries->iterations[restartIteration].open();

                log<codeLog::FILE_IO>("openPMD: (begin) read attr (%1% available)") % iteration.numAttributes();


                uint32_t slides = iteration.getAttribute("sim_slides").get<uint32_t>();
                log<codeLog::FILE_IO>("openPMD: value of sim_slides = %1%") % slides;

                uint32_t storedStepNumber = iteration.getAttribute("iteration").get<uint32_t>();
                log<codeLog::FILE_IO>("openPMD: value of iteration = %1%") % storedStepNumber;

                ACCLIB_ASSERT(storedStepNumber == restartIteration);

                log<codeLog::FILE_IO>("openPMD: Setting performSlide count for moving window to %1%") % slides;
                WindowSlider::sharedInstance().setSlidesDone(slides, restartIteration);

                DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();
                gc.applySlides(slides);

                mThreadState.window = WindowSlider::sharedInstance().makeDomainWindow(restartIteration);
                mThreadState.windowOriginInDomain = NdVector<spatialDims>::create(0);

                refreshPmlViews(restartIteration);

                meta::IndexSweep<SnapshotFieldSeq, FieldRestoreFunctor<boost::mpl::_1>> EachFieldLoader;
                EachFieldLoader(&mThreadState, restartIteration);

                meta::IndexSweep<SnapshotSpeciesSeq, RestartSpeciesLoader<boost::mpl::_1>> EachSpeciesLoader;
                EachSpeciesLoader(&mThreadState, restartIteration, restoreChunkSize);

                restoreRngStates(&mThreadState, restartIteration);

                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto globalIdSource = dc.get<IdAllocator>("nextJobId");

                IdAllocator::State restoredIdState;
                ReadRankScalars<uint64_t, uint64_t>()(
                    mThreadState,
                    restartIteration,
                    "plasmasim",
                    "globalIdSource",
                    "firstId",
                    &restoredIdState.firstId,
                    "maxRankCount",
                    &restoredIdState.maxRankCount);
                ReadRankScalars<uint64_t>()(
                    mThreadState,
                    restartIteration,
                    "plasmasim",
                    "globalIdSource",
                    "nextFreeId",
                    &restoredIdState.nextFreeId);
                log<codeLog::FILE_IO>("Setting next free id on current rank: %1%") % restoredIdState.nextFreeId;
                globalIdSource->writeState(restoredIdState);

                log<codeLog::FILE_IO>("Initializing field background state");
                auto backgroundFieldStage = dc.get<simulation::stage::AmbientFieldStage>("AmbientFieldStage");
                ::openPMD::Container<::openPMD::Mesh>& meshes = iteration.meshes;
                bool fileHasBackground = true;
                if(meshes.containsAttribute("BackgroundFieldIncluded"))
                {
                    fileHasBackground = meshes.getAttribute("BackgroundFieldIncluded").get<bool>();
                }
                backgroundFieldStage->restart(fileHasBackground);

                eventHub::currentTransactionEvent().awaitTaskDone();

                mThreadState.releaseSeries();
            }

        private:
            void clearFieldBuffer()
            {
                mThreadState.stagingGrid.resize(0);
            }

            void beginWriteCycle()
            {
            }

            void writeSnapshot(uint32_t currentStep)
            {
                eventHub::syncAllRanks(Environment<spatialDims>::get().DomainDecomposer().getCommLink().getCartComm());

                acclib::Selection<spatialDims> const ownedDomain = Environment<spatialDims>::get().GridPartition().getLocalRegion();
                mThreadState.cellSetup = m_cellLayout;

                for(uint32_t i = 0; i < spatialDims; ++i)
                {
                    mThreadState.windowOriginInDomain[i]
                        = std::max(0, mThreadState.window.globalDimensions.offset[i] - ownedDomain.offset[i]);
                }

#    if (ALPAKA_ACC_GPU_CUDA_ENABLED || ALPAKA_ACC_GPU_HIP_ENABLED)
                if(mThreadState.strategy == SpeciesWriteMode::ADIOS && lastSpeciesCopyStep != currentStep)
                {
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

                    auto heapAllocBuffer = dc.get<HeapMirrorBuffer<DeviceMemoryPool>>(HeapMirrorBuffer<DeviceMemoryPool>::getName());
                    heapAllocBuffer->synchronize();


                    meta::IndexSweep<SnapshotSpeciesSeq, SpeciesHostCopier<boost::mpl::_1>> speciesHostCopier;
                    speciesHostCopier();
                    lastSpeciesCopyStep = currentStep;
                }
#    endif

                StopWatch timer;
                timer.markStart();
                beginWriteCycle();

                write(&mThreadState, currentStep, mpiTransportArgs);

                clearFieldBuffer();
                timer.markEnd();
                double interval = timer.getElapsedMs();
                mThreadState.times.push_back(interval);
                double average = std::accumulate(mThreadState.times.begin(), mThreadState.times.end(), 0);
                average /= mThreadState.times.size();
                log<codeLog::FILE_IO>("openPMD: IO plugin ran for %1% (average: %2%)") % timer.formatElapsedTime(interval)
                    % timer.formatElapsedTime(average);
            }

            static void setFieldAttributes(
                WriterThreadState* params,
                uint32_t const currentStep,
                std::vector<scalar_64> const& unitDimension,
                scalar_X timeOffset,
                ::openPMD::Mesh& mesh)
            {
                static constexpr ::openPMD::UnitDimension siBaseDimensions[7]
                    = {::openPMD::UnitDimension::L,
                       ::openPMD::UnitDimension::M,
                       ::openPMD::UnitDimension::T,
                       ::openPMD::UnitDimension::I,
                       ::openPMD::UnitDimension::theta,
                       ::openPMD::UnitDimension::N,
                       ::openPMD::UnitDimension::J};
                std::map<::openPMD::UnitDimension, double> unitDimMap;
                for(unsigned i = 0; i < 7; ++i)
                {
                    unitDimMap[siBaseDimensions[i]] = unitDimension[i];
                }

                mesh.setUnitDimension(unitDimMap);
                mesh.setTimeOffset<scalar_X>(timeOffset);
                mesh.setGeometry(::openPMD::Mesh::Geometry::cartesian);
                mesh.setDataOrder(::openPMD::Mesh::DataOrder::C);

                if constexpr(spatialDims == AXES2)
                {
                    std::vector<std::string> axisLabels = {"y", "x"};
                    mesh.setAxisLabels(axisLabels);
                }
                if constexpr(spatialDims == AXES3)
                {
                    std::vector<std::string> axisLabels = {"z", "y", "x"};
                    mesh.setAxisLabels(axisLabels);
                }

                std::vector<scalar_X> gridSpacing(spatialDims, 0.0);
                for(uint32_t d = 0; d < spatialDims; ++d)
                    gridSpacing.at(spatialDims - 1 - d) = sim.scaledUnits.getCellExtent()[d];

                mesh.setGridSpacing(gridSpacing);

                NdVector<spatialDims> globalWindowShift;
                acclib::Selection<spatialDims> const ownedDomain = Environment<spatialDims>::get().GridPartition().getLocalRegion();
                uint32_t const slideCount = WindowSlider::sharedInstance().readSlidesDone(currentStep);
                globalWindowShift.y() += slideCount * ownedDomain.size.y();

                std::vector<scalar_64> gridGlobalOffset(spatialDims, 0.0);
                for(uint32_t d = 0; d < spatialDims; ++d)
                    gridGlobalOffset.at(spatialDims - 1 - d)
                        = scalar_64(sim.scaledUnits.getCellExtent()[d])
                          * scalar_64(params->window.globalDimensions.offset[d] + globalWindowShift[d]);

                mesh.setGridGlobalOffset(std::move(gridGlobalOffset));
                mesh.setGridUnitSI(sim.unit.length());
                mesh.setAttribute("fieldSmoothing", "none");
            }

            template<typename ScalarElementType, typename FieldStagingBuffer>
            static void storeFieldRecord(
                WriterThreadState* params,
                uint32_t currentStep,
                uint32_t const recordComponentCount,
                std::string name,
                FieldStagingBuffer& buffer,
                std::vector<scalar_64> unit,
                std::vector<scalar_64> unitDimension,
                std::vector<std::vector<scalar_X>> inCellOffsets,
                scalar_X timeOffset,
                bool isDomainLimited,
                bool announceFieldStart = true,
                std::optional<NdVector<spatialDims>> const& localStartOverride = std::nullopt,
                std::optional<NdVector<spatialDims>> const& localExtentOverride = std::nullopt,
                std::optional<NdVector<spatialDims>> const& globalExtentOverride = std::nullopt,
                std::optional<NdVector<spatialDims>> const& sourceOriginOverride = std::nullopt)
            {
                auto const component_name_table = plugins::misc::makeComponentLabels(recordComponentCount);
                std::optional<std::string> meshSubPath = std::nullopt;
                if(recordComponentCount == 1)
                {
                    auto splitted = ::openPMD::auxiliary::split(name, "/");
                    switch(splitted.size())
                    {
                    case 1:
                        break;
                    case 2:
                        name = splitted.at(0);
                        meshSubPath = splitted.at(1);
                        break;
                    default:
                        throw std::runtime_error(
                            "Internal error: Illegal mesh name '" + name
                            + "'. The mesh name must contain either no slashes '/' at all or exactly one slash. (The "
                              "latter case bears a special meaning.)");
                    }
                }
                ::openPMD::Datatype const recordDatatype = ::openPMD::determineDatatype<ScalarElementType>();

                if(recordDatatype == ::openPMD::Datatype::UNDEFINED)
                {
                    throw std::runtime_error(
                        "[openPMD plugin] Trying to write a field of a datatype unknown to openPMD.");
                }

                ACCLIB_ASSERT(unit.size() == recordComponentCount);
                ACCLIB_ASSERT(inCellOffsets.size() == recordComponentCount);
                for(uint32_t n = 0; n < recordComponentCount; ++n)
                    ACCLIB_ASSERT(inCellOffsets.at(n).size() == spatialDims);
                ACCLIB_ASSERT(unitDimension.size() == 7);

                auto const hostFieldView = getHostView(buffer);
                log<codeLog::FILE_IO>("openPMD: write field: %1% %2% %3%") % name % recordComponentCount
                    % hostFieldView.dataPointer();
                if(announceFieldStart)
                {
                    params->m_timeMarks.now<std::chrono::milliseconds>("Begin write field " + name);
                }

                ExtentLayout<spatialDims> guardedFieldLayout = buffer.getCellLayout();
                NdVector<spatialDims> bufferSize = guardedFieldLayout.totalExtentND();

                NdVector<spatialDims> windowLocalExtent = params->window.localDimensions.size;
                NdVector<spatialDims> windowOriginInBuffer = guardedFieldLayout.guardExtentND() + params->windowOriginInDomain;
                std::vector<char>& stagingGrid = params->stagingGrid;

                acclib::math::UInt64<spatialDims> localExtentDims = windowLocalExtent;
                acclib::math::UInt64<spatialDims> localStartDims = params->window.localDimensions.offset;
                acclib::math::UInt64<spatialDims> globalExtentDims = params->window.globalDimensions.size;
                bool const useCustomLayout = localStartOverride.has_value()
                                                  && localExtentOverride.has_value()
                                                  && globalExtentOverride.has_value();
                if(useCustomLayout)
                {
                    windowLocalExtent = *localExtentOverride;
                    windowOriginInBuffer = sourceOriginOverride.value_or(guardedFieldLayout.guardExtentND());
                    localExtentDims = precisionConvert<uint64_t>(windowLocalExtent);
                    localStartDims = precisionConvert<uint64_t>(*localStartOverride);
                    globalExtentDims = precisionConvert<uint64_t>(*globalExtentOverride);
                }

                auto const cellCount = windowLocalExtent.componentProduct();
                bool const hasLocalCells = cellCount != 0;
                eventHub::currentTransactionEvent().awaitTaskDone();
                int const localData = static_cast<int>(hasLocalCells);
                int reducedDataFlag = 0;
                REQUIRE_MPI_SUCCESS(MPI_Allreduce(&localData, &reducedDataFlag, 1, MPI_INT, MPI_LOR, params->communicator));
                bool const anyRankHasData = reducedDataFlag != 0;

                ::openPMD::Iteration iteration = params->activeSeries->writeIterations()[currentStep].open();

                if(!anyRankHasData)
                {
                    for(uint32_t d = 0; d < recordComponentCount; d++)
                    {
                        params->activeSeries->flush(FlushTargetConfig::Disk);
                    }
                    return;
                }

                {
                    std::stringstream description;
                    description << ": " << (cellCount * sizeof(ScalarElementType) * recordComponentCount) << " bytes for "
                                << cellCount << " cells";
                    params->m_timeMarks.append(description.str());
                }

                ::openPMD::Mesh mesh = iteration.meshes[name];

                setFieldAttributes(params, currentStep, unitDimension, timeOffset, mesh);

                for(uint32_t d = 0; d < recordComponentCount; d++)
                {
                    ::openPMD::MeshRecordComponent mrc = [&]() -> ::openPMD::MeshRecordComponent
                    {
                        if(recordComponentCount > 1)
                        {
                            return mesh[component_name_table[d]];
                        }
                        else if(meshSubPath.has_value())
                        {
                            return mesh[*meshSubPath];
                        }
                        else
                        {
                            return mesh;
                        }
                    }();

                    params->setupRecordDataset<spatialDims>(mrc, recordDatatype, globalExtentDims);

                    mrc.setPosition(inCellOffsets.at(d));
                    mrc.setUnitSI(unit.at(d));

                    params->m_timeMarks.now<std::chrono::milliseconds>(
                        "\tComponent " + std::to_string(d) + " prepare");

                    if(hasLocalCells)
                    {
                        auto span = mrc.template storeChunk<ScalarElementType>(
                            toStdVector(localStartDims),
                            toStdVector(localExtentDims),
                            [&stagingGrid](size_t size)
                            {
                                stagingGrid.resize(sizeof(ScalarElementType) * size);
                                return std::shared_ptr<ScalarElementType>{
                                    reinterpret_cast<ScalarElementType*>(stagingGrid.data()),
                                    [](auto*) {}};
                            });
                        auto recordSpanTarget = span.currentBuffer();

                        size_t const bufferPlaneElems = bufferSize[1] * bufferSize[0] * recordComponentCount;
                        size_t const windowPlaneElems = windowLocalExtent[1] * windowLocalExtent[0];

                        int const zCount = spatialDims == AXES3 ? windowLocalExtent[2] : 1;
                        int const zGuardCells = spatialDims == AXES3 ? windowOriginInBuffer[2] : 0;
                        auto const* ptr = hostFieldView.dataPointer();
                        auto const* componentPtr = reinterpret_cast<ScalarElementType const*>(ptr);
                        for(int z = 0; z < zCount; ++z)
                        {
                            for(int y = 0; y < windowLocalExtent[1]; ++y)
                            {
                                size_t const src_line_offset = (z + zGuardCells) * bufferPlaneElems
                                                              + (y + windowOriginInBuffer[1]) * bufferSize[0] * recordComponentCount;

                                size_t const dst_line_offset = z * windowPlaneElems + y * windowLocalExtent[0];

                                for(int x = 0; x < windowLocalExtent[0]; ++x)
                                {
                                    size_t src_elem_index = src_line_offset + (x + windowOriginInBuffer[0]) * recordComponentCount + d;
                                    size_t dst_elem_index = dst_line_offset + x;

                                    recordSpanTarget[dst_elem_index] = componentPtr[src_elem_index];
                                }
                            }
                        }
                    }

                    eventHub::currentTransactionEvent().awaitTaskDone();
                    params->m_timeMarks.now<std::chrono::milliseconds>("\tComponent " + std::to_string(d) + " flush");
                    params->activeSeries->flush(FlushTargetConfig::Disk);
                    params->m_timeMarks.now<std::chrono::milliseconds>("\tComponent " + std::to_string(d) + " end");
                }
            }

            template<typename T_ParticlePredicate>
            struct SpeciesWriterInvoker
            {
                template<typename IndexVec>
                void operator()(
                    std::vector<std::string> const& requestedSourceNames,
                    WriterThreadState* params,
                    uint32_t const currentStep,
                    IndexVec const domainOriginCells)
                {
                    bool const isSourceRequested
                        = plugins::misc::hasElement(requestedSourceNames, T_ParticlePredicate::getName());

                    if(isSourceRequested)
                    {
                        SpeciesWriter<T_ParticlePredicate> speciesEmitter;
                        speciesEmitter(params, currentStep, domainOriginCells);
                    }
                }
            };

            template<typename T_QuantityKind>
            struct FieldExtractorInvoker
            {
                void operator()(
                    std::vector<std::string> const& requestedSourceNames,
                    WriterThreadState* params,
                    uint32_t const currentStep)
                {
                    bool const isSourceRequested
                        = plugins::misc::hasElement(requestedSourceNames, T_QuantityKind::getName());

                    if(isSourceRequested)
                    {
                        FieldDataExtractor<T_QuantityKind> fieldExtractor;
                        fieldExtractor(params, currentStep);
                    }
                }
            };

            void write(WriterThreadState* threadState, uint32_t const currentStep, std::string mpiTransportArgs)
            {
                threadState->m_timeMarks.now<std::chrono::milliseconds>(
                    "Beginning iteration " + std::to_string(currentStep));
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                acclib::Selection<spatialDims> const ownedDomain = gridPartition.getLocalRegion();
                acclib::Selection<spatialDims> const whole_domain = gridPartition.getGlobalRegion();
                NdVector<spatialDims> particleToGlobalShift(ownedDomain.offset + whole_domain.offset);

                std::vector<std::string> requestedSourceNames;
                if(m_helpHandle->autoEnroll)
                {
                    requestedSourceNames = m_helpHandle->activeSourceNames(currentStep, m_instanceId);
                }

                bool writeAllFields = plugins::misc::hasElement(requestedSourceNames, "fields_all");

                if(threadState->activeSeries)
                {
                    log<codeLog::FILE_IO>("openPMD: Series still open, reusing");
                }
                else
                {
                    log<codeLog::FILE_IO>("openPMD: opening Series %1%") % threadState->fileName;
                    threadState->openOutputSeries(threadState->fileOpenMode);
                }

                MetaAttributeWriter metaAttributeWriter;
                metaAttributeWriter(
                    *threadState->activeSeries,
                    (*threadState->activeSeries).writeIterations()[currentStep],
                    currentStep);

                bool writeAllSpecies = plugins::misc::hasElement(requestedSourceNames, "species_all");

                if(threadState->isNoOutputStep(currentStep))
                {
                    log<codeLog::FILE_IO>(
                        "openPMD: skipping mesh and particle data for empty output iteration %1%")
                        % currentStep;

                    eventHub::currentTransactionEvent().awaitTaskDone();
                    mThreadState.m_timeMarks.now<std::chrono::milliseconds>(
                        "Closing iteration " + std::to_string(currentStep));
                    mThreadState.activeSeries->writeIterations()[currentStep].close();
                    mThreadState.m_timeMarks.now<std::chrono::milliseconds>("Done.");
                    mThreadState.m_timeMarks.flush();
                    return;
                }

                log<codeLog::FILE_IO>("openPMD: (begin) writing fields.");
                if(threadState->isRestartDump)
                {
                    meta::IndexSweep<SnapshotFieldSeq, FieldDataExtractor<boost::mpl::_1>> EachFieldExtractor;
                    EachFieldExtractor(threadState, currentStep);
                }
                else
                {
                    if(writeAllFields)
                    {
                        meta::IndexSweep<SavedFieldList, FieldDataExtractor<boost::mpl::_1>> EachFieldExtractor;
                        EachFieldExtractor(threadState, currentStep);
                    }

                    meta::IndexSweep<typename Help::AllFieldDataSources, FieldExtractorInvoker<boost::mpl::_1>>{}(
                        requestedSourceNames,
                        threadState,
                        currentStep);
                }
                log<codeLog::FILE_IO>("openPMD: ( end ) writing fields.");


                log<codeLog::FILE_IO>("openPMD: (begin) writing particle species.");
                if(threadState->isRestartDump)
                {
                    meta::IndexSweep<
                        SnapshotSpeciesSeq,
                        SpeciesWriter<
                            plugins::misc::SpeciesWithFilter<boost::mpl::_1>,
                            plugins::misc::SpeciesWithAllFilter<boost::mpl::_1>>>
                        speciesEmitter;
                    speciesEmitter(threadState, currentStep, particleToGlobalShift);
                }
                else
                {
                    if(writeAllSpecies)
                    {
                        meta::IndexSweep<
                            SavedParticleList,
                            SpeciesWriter<plugins::misc::SpeciesWithAllFilter<boost::mpl::_1>>>
                            speciesEmitter;
                        speciesEmitter(threadState, currentStep, particleToGlobalShift);
                    }
                    else
                    {
                        using EverySpeciesSeq = typename acclib::
                            TransformList<AllSpeciesList, plugins::misc::SpeciesWithAllFilter<boost::mpl::_1>>::type;
                        meta::IndexSweep<EverySpeciesSeq, SpeciesWriterInvoker<boost::mpl::_1>>{}(
                            requestedSourceNames,
                            threadState,
                            currentStep,
                            particleToGlobalShift);
                    }

                    meta::IndexSweep<typename Help::AllSuitableSpeciesSources, SpeciesWriterInvoker<boost::mpl::_1>>{}(
                        requestedSourceNames,
                        threadState,
                        currentStep,
                        particleToGlobalShift);
                }
                log<codeLog::FILE_IO>("openPMD: ( end ) writing particle species.");

                if(threadState->isRestartDump)
                {
                    log<codeLog::FILE_IO>("openPMD: ( begin ) writing RNG states.");
                    exportRngStates(threadState, currentStep);
                    log<codeLog::FILE_IO>("openPMD: ( end ) writing RNG states.");
                }

                if(threadState->isRestartDump)
                {
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto globalIdSource = dc.get<IdAllocator>("nextJobId");
                    auto currentIdState = globalIdSource->readState();
                    log<codeLog::FILE_IO>("openPMD: Writing IdAllocator state (StartId: %1%, NextId: %2%, "
                                              "maxRankCount: %3%)")
                        % currentIdState.firstId % currentIdState.nextFreeId % currentIdState.maxRankCount;

                    WriteRankScalars<uint64_t, uint64_t> storeIdStartValue(
                        "plasmasim",
                        "globalIdSource",
                        "firstId",
                        "maxRankCount");
                    WriteRankScalars<uint64_t, uint64_t> storeIdNextValue("plasmasim", "globalIdSource", "nextFreeId");
                    storeIdStartValue(
                        *threadState,
                        currentStep,
                        currentIdState.firstId,
                        currentIdState.maxRankCount);
                    storeIdNextValue(*threadState, currentStep, currentIdState.nextFreeId);
                }

                eventHub::currentTransactionEvent().awaitTaskDone();
                mThreadState.m_timeMarks.now<std::chrono::milliseconds>(
                    "Closing iteration " + std::to_string(currentStep));
                mThreadState.activeSeries->writeIterations()[currentStep].close();
                mThreadState.m_timeMarks.now<std::chrono::milliseconds>("Done.");
                mThreadState.m_timeMarks.flush();

                return;
            }

            WriterThreadState mThreadState;

            std::shared_ptr<Help> m_helpHandle;
            size_t m_instanceId;

            TilingDesc* m_cellLayout;

            std::string dumpRootDir;

            std::string mpiTransportArgs;

            uint32_t lastSpeciesCopyStep;

            NdVector<spatialDims> mpi_grid_pos;
            NdVector<spatialDims> mpi_grid_size;
        };

        inline std::shared_ptr<plugins::multi::IVariant> Help::create(
            std::shared_ptr<plugins::multi::IVariantFactory>& help,
            size_t const id,
            TilingDesc* cellSetup)
        {
            return std::shared_ptr<plugins::multi::IVariant>(new fileOutputBackend(help, id, cellSetup));
        }

        std::shared_ptr<plugins::multi::IVariantFactory> makeWriterHelp()
        {
            return std::shared_ptr<plugins::multi::IVariantFactory>(new Help{});
        }

    }

    namespace toml
    {
        void emitTomlLog(char const* message, size_t argCount, char const* const* argValues)
        {
            auto logStream = log<codeLog::FILE_IO>(message);
            for(size_t i = 0; i < argCount; ++i)
            {
                logStream = logStream % argValues[i];
            }
        }

        std::vector<StepRange> parseStepRanges(std::string const& formatTimeSlice)
        {
            std::vector<StepRange> res;
            auto parsed = acclib::moduleSystem::stringToTimeSlices(formatTimeSlice);
            res.reserve(parsed.size());
            std::transform(
                parsed.begin(),
                parsed.end(),
                std::back_inserter(res),
                [](acclib::moduleSystem::Slice sliceSpec) -> StepRange
                { return {sliceSpec.values[0], sliceSpec.values[1], sliceSpec.values[2]}; });
            return res;
        }
    }
}

CODE_REGISTER_PLUGIN(plasmasim::plugins::multi::Master<plasmasim::openPMD::fileOutputBackend>);
#endif
