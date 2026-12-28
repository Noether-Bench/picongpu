

#pragma once

namespace plasmasim
{
    namespace SI
    {
        constexpr scalar_64 GYRO_PERIOD_SI = 0.825e-12;

        constexpr scalar_64 TIME_STEP_SI = GYRO_PERIOD_SI / 50.;

        constexpr scalar_64 VOXEL_WIDTH_SI = 8.6e-6;
        constexpr scalar_64 VOXEL_HEIGHT_SI = VOXEL_WIDTH_SI;
        constexpr scalar_64 VOXEL_DEPTH_SI = VOXEL_WIDTH_SI;

        constexpr scalar_64 REFERENCE_DENSITY_SI = 1.0 / (VOXEL_WIDTH_SI * VOXEL_HEIGHT_SI * VOXEL_DEPTH_SI);
    }

    constexpr uint32_t NOMINAL_PARTICLES_PER_VOXEL = 1u;
}
