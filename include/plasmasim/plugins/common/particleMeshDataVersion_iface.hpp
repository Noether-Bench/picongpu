#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include <compare>

namespace plasmasim
{
    namespace openPMD
    {
        static constexpr int plasmasimIOVersionMajor = 5;

        static constexpr int plasmasimIOVersionMinor = 0;

        static constexpr int minReadableIOMajor{5};

        static_assert(
            !(plasmasimIOVersionMajor < minReadableIOMajor),
            "Writer version must not be older than the minimum readable version");

    }
}

#endif
