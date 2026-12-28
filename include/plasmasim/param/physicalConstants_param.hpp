

#pragma once

namespace plasmasim
{
    constexpr scalar_64 PI = acclib::math::Pi<scalar_64>::value;

    namespace SI
    {
        constexpr scalar_64 VACUUM_LIGHT_VELOCITY_SI = 2.99792458e8;

        constexpr scalar_64 VACUUM_PERMEABILITY_SI = 1.25663706127e-6;

        constexpr scalar_64 VACUUM_PERMITTIVITY_SI = 1.0 / VACUUM_PERMEABILITY_SI / VACUUM_LIGHT_VELOCITY_SI / VACUUM_LIGHT_VELOCITY_SI;

        constexpr scalar_64 ELECTRON_REST_MASS_SI = 9.1093837139e-31;
        constexpr scalar_64 NEGATIVE_UNIT_CHARGE_SI = -1.602176634e-19;
    }
}
