
#if ENABLE_PARTICLE_MESH_DATA == 1

#    include "plasmasim/plugins/openPMD/toml.hpp"

#    include "plasmasim/plugins/common/MpiBroadcastText.hpp"
#    include "plasmasim/plugins/misc/hasElement.hpp"
#    include "plasmasim/plugins/misc/stripBlanks.hpp"
#    include "plasmasim/plugins/misc/splitString.hpp"

#    include <acclib/communication/comm_shared_defs.hpp>
#    include <acclib/filesystem.hpp>

#    include <chrono>
#    include <sstream>
#    include <thread>
#    include <utility>

#    include <mpi.h>
#    include <toml.hpp>

namespace
{
    using PeriodSchedule_t = std::vector<plasmasim::toml::ScheduleEntry>;

    void appendPeriods(PeriodSchedule_t& into, PeriodSchedule_t&& from)
    {
        for(auto& scheduleEntry : from)
        {
            into.push_back(std::move(scheduleEntry));
        }
    }

    using toml_t = toml::basic_value<toml::discard_comments>;

    PeriodSchedule_t parseSinkPeriods(toml::value::table_type const& periodEntries)
    {
        PeriodSchedule_t res;
        for(auto& pair : periodEntries)
        {
            std::vector<plasmasim::toml::StepRange> stepRanges = plasmasim::toml::parseStepRanges(pair.first);

            std::vector<std::string> sourceList;
            using array_result_t = toml::result<toml::value::array_type const*, toml::type_error>;
            auto sourceArrayResult = [&pair]() -> array_result_t
            {
                try
                {
                    return toml::ok(&pair.second.as_array());
                }
                catch(toml::type_error const& e)
                {
                    return toml::err(e);
                }
            }();
            if(sourceArrayResult.is_ok())
            {
                for(auto& value : *sourceArrayResult.as_ok())
                {
                    auto sourceItem = [&]()
                    {
                        try
                        {
                            return toml::get<std::string>(value);
                        }
                        catch(toml::type_error const&)
                        {
                            throw std::runtime_error(
                                "[openPMD plugin] Data sources in sourceConfigOption "
                                "file (TOML) must be a string or a vector of strings.");
                        }
                    }();
                    sourceList.push_back(std::move(sourceItem));
                }
            }
            else
            {
                auto sourceItem = [&]()
                {
                    try
                    {
                        return toml::get<std::string>(pair.second);
                    }
                    catch(toml::type_error const&)
                    {
                        throw std::runtime_error(
                            "[openPMD plugin] Data sources in sourceConfigOption "
                            "file (TOML) must be a string or a vector of strings.");
                    }
                }();
                sourceList.push_back(std::move(sourceItem));
            }

            for(auto& sliceSpec : stepRanges)
            {
                res.emplace_back(plasmasim::toml::ScheduleEntry{std::move(sliceSpec), sourceList});
            }
        }
        return res;
    }

    template<typename TargetType>
    bool convertSpecial(std::string const& tomlEntryName, toml::value const&, TargetType& target)
    {
        return false;
    }

    template<>
    bool convertSpecial(std::string const& tomlEntryName, toml::value const& valueAtKey, std::string& target)
    {
        if(tomlEntryName == "backend_config" && valueAtKey.is_table())
        {
            target = toml::format(valueAtKey);
            return true;
        }
        return false;
    }

    void applyTomlToOptions(
        plasmasim::openPMD::WriterSettings& options,
        toml::value tomlNode,
        std::vector<std::unique_ptr<plasmasim::toml::ITomlOptionBinding>> collectTomlSpecs)
    {
        auto config_holder = std::make_any<toml::value const*>(&tomlNode);
        for(auto const& configKeyPath : collectTomlSpecs)
        {
            configKeyPath->applyOption(config_holder, options);
        }
    }

    PeriodSchedule_t parseTomlContent(
        plasmasim::toml::SourceSchedule& sourceList,
        std::vector<std::unique_ptr<plasmasim::toml::ITomlOptionBinding>> collectTomlSpecs,
        std::string const& content,
        std::string const& file = "unknown file")
    {
        auto data = [&content, &file]()
        {
            std::istringstream istream(content.c_str());
            return toml::parse(istream, file);
        }();

        applyTomlToOptions(sourceList.pluginOptions, data, std::move(collectTomlSpecs));

        if(not data.contains("sink"))
        {
            return {};
        }
        auto& sinkSection = [&data]() -> toml::value::table_type const&
        {
            try
            {
                return toml::find(data, "sink").as_table();
            }
            catch(toml::type_error const& e)
            {
                throw std::runtime_error(
                    "[openPMD plugin] Key 'sink' in sourceConfigOption file (TOML) must be a table (" + std::string(e.what())
                    + ")");
            }
        }();

        PeriodSchedule_t period;
        for(auto const& pair : sinkSection)
        {
            std::string const& sinkLabel = pair.first;
            (void) sinkLabel;
            toml::value const& sinkConfig = pair.second;
            if(not sinkConfig.contains("period"))
            {
                continue;
            }
            auto& periodEntries = [&sinkConfig]() -> toml::value::table_type const&
            {
                try
                {
                    return toml::find(sinkConfig, "period").as_table();
                }
                catch(toml::type_error const& e)
                {
                    throw std::runtime_error(
                        "[openPMD plugin] Key 'period' in sourceConfigOption file (TOML) must be a table ("
                        + std::string(e.what()) + ")");
                }
            }();
            appendPeriods(period, parseSinkPeriods(periodEntries));
        }
        return period;
    }

    template<typename DurationType>
    PeriodSchedule_t pollAndParseConfig(
        plasmasim::toml::SourceSchedule& sourceList,
        std::vector<std::unique_ptr<plasmasim::toml::ITomlOptionBinding>> collectTomlSpecs,
        std::string const path,
        DurationType const& pollInterval,
        DurationType const& timeout,
        MPI_Comm comm)
    {
        int rank;
        REQUIRE_MPI_SUCCESS(MPI_Comm_rank(comm, &rank));
        {
            char const* argValues[] = {path.c_str()};
            plasmasim::toml::emitTomlLog(
                "openPMD: Reading data requirements from sourceConfigOption file (TOML): '%1%'",
                1,
                argValues);
        }

        if(rank == 0)
        {
            using namespace std::literals::chrono_literals;

            char const* argValues[] = {path.c_str()};
            DurationType elapsedWait = 0s;
            while(!filesystemApi::exists(path))
            {
                plasmasim::toml::emitTomlLog("openPMD: Still waiting for sourceConfigOption file (TOML):\n\t%1%", 1, argValues);
                if(elapsedWait > timeout)
                {
                    std::stringstream errorMsg;
                    std::chrono::seconds const timeoutDuration = timeout;
                    errorMsg << "openPMD: sourceConfigOption file  (TOML)'" << path
                             << "' was not found within the timeout of " << timeoutDuration.count() << " seconds.";
                    throw std::runtime_error(errorMsg.str());
                }
                std::this_thread::sleep_for(pollInterval);
                elapsedWait += pollInterval;
            }
        }

        REQUIRE_MPI_SUCCESS(MPI_Barrier(comm));

        plasmasim::toml::emitTomlLog("openPMD: Reading sourceConfigOption file  (TOMLcollectively");
        std::string fileText = plasmasim::collective_file_read(path, comm);

        return parseTomlContent(sourceList, std::move(collectTomlSpecs), fileText, path);
    }
}

namespace plasmasim
{
    namespace toml
    {
        using namespace std::literals::chrono_literals;
        constexpr std::chrono::seconds const POLL_INTERVAL = 5s;
        constexpr std::chrono::seconds const TIMEOUT = 5min;

        template<typename TargetType>
        void TomlOptionBinding<TargetType>::applyOption(std::any node_any, openPMD::WriterSettings& options) const
        {
            auto tomlNode = std::any_cast<::toml::value const*>(node_any);
            if(!tomlNode->contains(optionKey))
            {
                return;
            }
            if(convertSpecial<TargetType>(optionKey, tomlNode->at(optionKey), options.*destination))
            {
                return;
            }
            try
            {
                options.*destination = ::toml::find<TargetType>(*tomlNode, optionKey);
            }
            catch(::toml::type_error const& e)
            {
                throw std::runtime_error(
                    "[openPMD plugin] Global key '" + optionKey + "' has an invalid type: " + std::string(e.what()));
            }
        }
        template struct TomlOptionBinding<std::string>;
        template struct TomlOptionBinding<bool>;
        template struct TomlOptionBinding<int64_t>;
        template struct TomlOptionBinding<size_t>;

        std::string StepRange::formatTimeSlice() const
        {
            return std::to_string(start) + ':' + std::to_string(end) + ':' + std::to_string(period);
        }

        SourceSchedule::SourceSchedule(
            std::string const& configFilePath,
            std::vector<std::unique_ptr<plasmasim::toml::ITomlOptionBinding>> collectTomlSpecs,
            std::vector<std::string> const& permittedSourceNames,
            MPI_Comm comm,
            openPMD::WriterSettings pluginOptions_in)
            : pluginOptions{std::move(pluginOptions_in)}
        {
            m_entries = pollAndParseConfig(*this, std::move(collectTomlSpecs), configFilePath, POLL_INTERVAL, TIMEOUT, comm);
            for(auto& scheduleEntry : m_entries)
            {
                for(auto const& source : scheduleEntry.sources)
                {
                    if(!plugins::misc::hasElement(permittedSourceNames, source))
                    {
                        throw std::runtime_error("[openPMD plugin]: unknown data source '" + source + "'");
                    }
                }
            }
        }

        std::vector<std::string> SourceSchedule::activeSourceNames(StepNumber_t currentStep) const
        {
            std::set<std::string> result;
            for(ScheduleEntry const& period : m_entries)
            {
                auto const& stepRange = period.sliceSpec;
                if(currentStep >= stepRange.start
                   && (currentStep - stepRange.start) % stepRange.period == 0
                   && currentStep <= stepRange.end)
                {
                    for(std::string const& source : period.sources)
                    {
                        result.insert(source);
                    }
                }
            }
            return {result.begin(), result.end()};
        }

        std::string SourceSchedule::periods() const
        {
            std::vector<std::string> sliceStrings;
            for(auto const& scheduleEntry : m_entries)
            {
                sliceStrings.push_back(scheduleEntry.sliceSpec.formatTimeSlice());
            }
            if(sliceStrings.empty())
            {
                return {};
            }
            std::stringstream joinStream;
            auto iterator = sliceStrings.begin();
            joinStream << *iterator;
            for(; iterator != sliceStrings.end(); ++iterator)
            {
                joinStream << "," << *iterator;
            }
            return joinStream.str();
        }
    }
}

#endif
