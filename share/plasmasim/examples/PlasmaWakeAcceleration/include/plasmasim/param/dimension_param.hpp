
#pragma once

#ifndef PARAM_SPATIAL_DIM
#    define PARAM_SPATIAL_DIM AXES3
#endif

#define SIMULATION_DIM PARAM_SPATIAL_DIM

namespace plasmasim
{
    constexpr uint32_t spatialDims = SIMULATION_DIM;
}
