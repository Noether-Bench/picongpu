

#pragma once

namespace plasmasim
{
    namespace SI
    {
        constexpr scalar_64 TIME_STEP_SI = 0.64e-16;

        constexpr scalar_64 VOXEL_WIDTH_SI = 0.16e-6;
        constexpr scalar_64 VOXEL_HEIGHT_SI = 0.40e-7;
        constexpr scalar_64 VOXEL_DEPTH_SI = VOXEL_WIDTH_SI;

#ifdef PARAM_LONE_PARTICLE
        constexpr scalar_64 REFERENCE_DENSITY_SI = 1.0 / (VOXEL_WIDTH_SI * VOXEL_HEIGHT_SI * VOXEL_DEPTH_SI);
#else
        constexpr scalar_64 REFERENCE_DENSITY_SI = 1.e25;
#endif
    }

#ifdef PARAM_LONE_PARTICLE
    constexpr uint32_t NOMINAL_PARTICLES_PER_VOXEL = 1;
#else
    constexpr uint32_t NOMINAL_PARTICLES_PER_VOXEL = 6;
#endif
}
