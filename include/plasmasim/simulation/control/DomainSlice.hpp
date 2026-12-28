
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/mappings/simulation/Selection.hpp>
#include <acclib/types.hpp>

namespace plasmasim
{
    using namespace acclib;

    struct DomainSlice
    {
        Selection<spatialDims> globalDimensions;

        Selection<spatialDims> localDimensions;
    };
}
