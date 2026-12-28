

#pragma once

namespace plasmasim
{
    namespace SI
    {
        constexpr scalar_64 VOXEL_WIDTH_SI = 1.0;
        constexpr scalar_64 VOXEL_HEIGHT_SI = VOXEL_WIDTH_SI;
        constexpr scalar_64 VOXEL_DEPTH_SI = VOXEL_WIDTH_SI;

        constexpr scalar_64 TIME_STEP_SI = 0.5 * VOXEL_WIDTH_SI / VACUUM_LIGHT_VELOCITY_SI;

        constexpr scalar_64 REFERENCE_DENSITY_SI = 1.0 / (VOXEL_WIDTH_SI * VOXEL_HEIGHT_SI * VOXEL_DEPTH_SI);
    }

    constexpr uint32_t NOMINAL_PARTICLES_PER_VOXEL = 1u;
}
