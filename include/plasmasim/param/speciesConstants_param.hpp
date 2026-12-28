

#pragma once

namespace plasmasim
{
    constexpr scalar_X LORENTZ_THRESH = 1.005_X;

    constexpr scalar_X LORENTZ_INV_SQUARE_EMISSION_THRESH = 0.18_X;

    namespace SI
    {
        constexpr scalar_64 REFERENCE_MASS_SI = ELECTRON_REST_MASS_SI;

        constexpr scalar_64 REFERENCE_CHARGE_SI = NEGATIVE_UNIT_CHARGE_SI;
    }
}
