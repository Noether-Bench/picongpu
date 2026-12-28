#pragma once

#include <cstdint>
#include <string>
#include <tuple>

namespace plasmasim::openPMD
{
    struct WriterSettings
    {
        std::string fileName;
        std::string fileMidPart;
        std::string fileFormatTag;
        std::string prepStrategyText;
        std::string backendJsonText;
        std::string outputRangeText;
        std::string restartBackendJsonText;
        std::string accessModeText;
        size_t particleBufferMiB;
        int64_t blankDumpStep{};
        bool initOnDemand{};
    };
}
