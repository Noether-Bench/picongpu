
#pragma once

#include <acclib/static_assert.hpp>


ACCLIB_CASSERT_MSG(
    Nyquist_upper_bound_check,
    (plasmasim::plugins::farFieldEmission::emissionBandLimit::BandLimitFraction < 1.0));
ACCLIB_CASSERT_MSG(
    Nyquist_lower_bound_check,
    (plasmasim::plugins::farFieldEmission::emissionBandLimit::BandLimitFraction > 0.0));

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            namespace uniform_frequencies
            {
                constexpr scalar_X freq_min = SI::freq_min * sim.unit.time();
                constexpr scalar_X freq_max = SI::freq_max * sim.unit.time();
                constexpr scalar_X omega_step
                    = (scalar_X) ((freq_max - freq_min) / (scalar_X) (num_freq_samples - 1));

                constexpr unsigned int omega_per_block = numPageSlots;
                constexpr unsigned int omega_blocks = num_freq_samples / omega_per_block;
            }

            namespace log_spaced_frequencies
            {
                constexpr scalar_X freq_min = (SI::freq_min * sim.unit.time());
                constexpr scalar_X freq_max = (SI::freq_max * sim.unit.time());

                constexpr unsigned int omega_per_block = numPageSlots;
                constexpr unsigned int omega_blocks = num_freq_samples / omega_per_block;
            }

            namespace tabulated_frequencies
            {
                constexpr unsigned int omega_per_block = numPageSlots;
                constexpr unsigned int omega_blocks = num_freq_samples / omega_per_block;
            }

            namespace parameters
            {
                constexpr unsigned int observer_count = num_observers;
            }

        }
    }
}
