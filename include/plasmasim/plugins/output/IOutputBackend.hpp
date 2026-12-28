
#pragma once

#include "plasmasim/plugins/multi/IVariant.hpp"

#include <memory>
#include <string>

namespace plasmasim
{
    class IOutputBackend : public plugins::multi::IVariant
    {
    public:
        IOutputBackend() = default;

        ~IOutputBackend() override = default;

        virtual void saveCheckpoint(
            uint32_t currentStep,
            std::string const& checkpointFolder,
            std::string const& snapshotFilename)
            = 0;

        virtual void restoreSimState(
            uint32_t restartIteration,
            std::string const& resumeFolder,
            std::string const& restoreFilename,
            uint32_t restoreChunkSize)
            = 0;
    };

}
