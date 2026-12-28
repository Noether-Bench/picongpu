

#pragma once

namespace plasmasim
{
    namespace SI
    {
        constexpr scalar_64 GRID_SPACING_SI = 0.5e-3;

        constexpr scalar_64 VOXEL_WIDTH_SI = GRID_SPACING_SI;
        constexpr scalar_64 VOXEL_HEIGHT_SI = VOXEL_WIDTH_SI;
        constexpr scalar_64 VOXEL_DEPTH_SI = VOXEL_WIDTH_SI;

        constexpr scalar_64 COURANT_FRACTION = 0.999;
        constexpr scalar_64 SQRT_THREE = 1.73205080757;
        constexpr scalar_64 TIME_STEP_SI = COURANT_FRACTION * GRID_SPACING_SI / (VACUUM_LIGHT_VELOCITY_SI * SQRT_THREE);

        constexpr scalar_64 REFERENCE_DENSITY_SI = 1.e25;
    }

    constexpr uint32_t NOMINAL_PARTICLES_PER_VOXEL = 2u;
}
