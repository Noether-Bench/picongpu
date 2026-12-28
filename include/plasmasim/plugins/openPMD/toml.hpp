
#pragma once

#include "plasmasim/plugins/openPMD/Parameters.hpp"

#include <any>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <mpi.h>

namespace plasmasim
{
    namespace toml
    {
        struct ITomlOptionBinding
        {
            std::string optionKey;

            ITomlOptionBinding(std::string optionKey_in) : optionKey(std::move(optionKey_in))
            {
            }

            virtual ~ITomlOptionBinding() = default;

            virtual void applyOption(std::any tomlNode, openPMD::WriterSettings& options) const = 0;
        };

        template<typename TargetType>
        struct TomlOptionBinding : ITomlOptionBinding
        {
            TargetType openPMD::WriterSettings::* destination;

            TomlOptionBinding(std::string optionKey_in, TargetType openPMD::WriterSettings::* member_ptr_in)
                : ITomlOptionBinding{std::move(optionKey_in)}
                , destination(member_ptr_in)
            {
            }

            void applyOption(std::any tomlNode, openPMD::WriterSettings& options) const override;
        };

        template<typename TargetType, typename... Args>
        auto makeTomlOption(Args&&... args) -> std::unique_ptr<ITomlOptionBinding>
        {
            return std::unique_ptr<ITomlOptionBinding>(new TomlOptionBinding<TargetType>{std::forward<Args>(args)...});
        }

        struct StepRange
        {
            uint32_t start = 0;
            uint32_t end = std::numeric_limits<uint32_t>::max();
            uint32_t period = 1;

            std::string formatTimeSlice() const;
        };

        struct ScheduleEntry
        {
            StepRange sliceSpec;
            std::vector<std::string> sources;
        };

        class SourceSchedule
        {
        public:
            using StepNumber_t = uint32_t;

        private:
            std::vector<ScheduleEntry> m_entries;

        public:
            openPMD::WriterSettings pluginOptions;

            SourceSchedule(
                std::string const& configFilePath,
                std::vector<std::unique_ptr<plasmasim::toml::ITomlOptionBinding>> collectTomlSpecs,
                std::vector<std::string> const& permittedSourceNames,
                MPI_Comm comm,
                openPMD::WriterSettings resolveSettings);

            std::vector<std::string> activeSourceNames(StepNumber_t step) const;

            std::string periods() const;
        };

        void emitTomlLog(char const* message, size_t arg_count = 0, char const* const* argValues = nullptr);
        std::vector<StepRange> parseStepRanges(std::string const&);
    }
}
