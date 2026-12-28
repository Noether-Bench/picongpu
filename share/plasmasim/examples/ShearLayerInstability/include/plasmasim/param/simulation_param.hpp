

#pragma once

namespace plasmasim
{
    namespace SI
    {
        constexpr scalar_64 TIME_STEP_SI = 1.79e-16;

        constexpr scalar_64 VOXEL_WIDTH_SI = 9.34635e-8;
        constexpr scalar_64 VOXEL_HEIGHT_SI = VOXEL_WIDTH_SI;
        constexpr scalar_64 VOXEL_DEPTH_SI = VOXEL_WIDTH_SI;


        constexpr scalar_64 REFERENCE_DENSITY_SI = 1.e25;
    }

    constexpr uint32_t NOMINAL_PARTICLES_PER_VOXEL = 25u;
}
