

#pragma once

namespace plasmasim
{
    namespace SI
    {
        constexpr scalar_64 VOXEL_WIDTH_SI = 0.8e-6 / 384.;
        constexpr scalar_64 VOXEL_HEIGHT_SI = VOXEL_WIDTH_SI;
        constexpr scalar_64 VOXEL_DEPTH_SI = VOXEL_WIDTH_SI;

        constexpr scalar_64 TIME_STEP_SI = VOXEL_WIDTH_SI / (1.415 * VACUUM_LIGHT_VELOCITY_SI);

        constexpr scalar_64 nc = 1.11485e21 * 1.e6 / 0.8 / 0.8;
        constexpr scalar_64 REFERENCE_DENSITY_SI = 192. * nc;
    }

    constexpr uint32_t NOMINAL_PARTICLES_PER_VOXEL = 6;
}
