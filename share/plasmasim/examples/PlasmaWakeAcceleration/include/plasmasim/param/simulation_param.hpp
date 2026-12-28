

#pragma once

namespace plasmasim
{
    namespace SI
    {
        constexpr scalar_64 TIME_STEP_SI = 1.39e-16;

        constexpr scalar_64 VOXEL_WIDTH_SI = 0.1772e-6;
        constexpr scalar_64 VOXEL_HEIGHT_SI = 0.4430e-7;
        constexpr scalar_64 VOXEL_DEPTH_SI = VOXEL_WIDTH_SI;

#ifndef PARAM_NORM_DENSITY_SI
#    define PARAM_NORM_DENSITY_SI 1.e25
#endif
        constexpr scalar_64 REFERENCE_DENSITY_SI = PARAM_NORM_DENSITY_SI;
    }

    constexpr uint32_t NOMINAL_PARTICLES_PER_VOXEL = 2u;
}
