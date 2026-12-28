#pragma once

namespace plasmasim::openPMD
{
    namespace FlushTargetConfig
    {
        inline constexpr char const* const Disk = R"({"adios2": {"engine": {"preferred_flush_target": "disk"}}})";
        inline constexpr char const* const Buffer = R"({"adios2": {"engine": {"preferred_flush_target": "buffer"}}})";
    }
}
