
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/farFieldEmission/param.hpp"

#include <acclib/math/math.hpp>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            namespace log_spaced_frequencies
            {
                class FrequencyFunctor
                {
                public:
                    FrequencyFunctor(void)
                    {
                        log_omega_low = math::log(freq_min);
                        log_omega_step = (math::log(freq_max) - log_omega_low) / scalar_X(num_freq_samples - 1);
                    }

                    HOST_DEVICE_INLINE scalar_X operator()(int const ID)
                    {
                        return math::exp(log_omega_low + (scalar_X(ID)) * log_omega_step);
                    }

                    HOST_INLINE scalar_X get(int const ID)
                    {
                        return operator()(ID);
                    }

                private:
                    scalar_X log_omega_low;
                    scalar_X log_omega_step;
                };

                class InitFrequencyFunctor
                {
                public:
                    InitFrequencyFunctor(void) = default;

                    HOST_INLINE void Init(std::string const path)
                    {
                    }

                    HOST_INLINE FrequencyFunctor makeFunctor(void)
                    {
                        return {};
                    }
                };


            }
        }
    }
}
