

#pragma once

#ifndef PARAM_STEP_FRACTION
#    define PARAM_STEP_FRACTION 0.2
#endif

namespace plasmasim
{
    namespace SI
    {
        constexpr scalar_64 NORM_OMEGA_SI = 2.0 * PI * 3.0e8 * 1.0e6;

        constexpr scalar_64 NORM_TIME_SI = 2.0 * PI / NORM_OMEGA_SI;
        constexpr scalar_64 TIME_STEP_SI = PARAM_STEP_FRACTION * NORM_TIME_SI;

        constexpr scalar_64 NORM_LENGTH_SI = VACUUM_LIGHT_VELOCITY_SI * NORM_TIME_SI;
        constexpr scalar_64 VOXEL_WIDTH_SI = 2.0 * NORM_LENGTH_SI;
        constexpr scalar_64 VOXEL_HEIGHT_SI = VOXEL_WIDTH_SI;
        constexpr scalar_64 VOXEL_DEPTH_SI = VOXEL_WIDTH_SI;

        constexpr scalar_64 REFERENCE_DENSITY_SI = VACUUM_PERMITTIVITY_SI * ELECTRON_REST_MASS_SI * NORM_OMEGA_SI * NORM_OMEGA_SI
                                             / NEGATIVE_UNIT_CHARGE_SI / NEGATIVE_UNIT_CHARGE_SI;
    }

    constexpr uint32_t NOMINAL_PARTICLES_PER_VOXEL = 100u;
}
