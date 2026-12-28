
#pragma once

#include "plasmasim/fields/injectedFieldModule/profiles/ProfileSettings_iface.hpp"

namespace plasmasim::fields::injectedFieldModule::profiles
{
    namespace defaults
    {
        struct SpectralPhasePulseSettings : public ProfileSettings
        {
            static constexpr scalar_64 WAIST_SI = 5.0e-6 / 1.17741;

            static constexpr scalar_64 WINDOW_FACTOR = 17.0;

            static constexpr scalar_X SPECTRUM_CUTOFF_SIGMAS = 6._X;


            static constexpr scalar_64 SPATIAL_DISPERSION_SI = 0.0;

            static constexpr scalar_64 ANGULAR_DISPERSION_SI = 0.0;

            static constexpr scalar_64 SECOND_ORDER_PHASE_SI = 0.0;

            static constexpr scalar_64 THIRD_ORDER_PHASE_SI = 0.0;
        };
    }

    template<typename T_Settings = defaults::SpectralPhasePulseSettings>
    struct SpectralPhasePulse;
}
