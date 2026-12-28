
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/transitionEmission/param.hpp"

namespace plasmasim
{
    namespace plugins
    {
        namespace transitionEmission
        {
            namespace logSpacedFrequencies
            {
                class FrequencyFunctor
                {
                public:
                    FrequencyFunctor(void)
                        : log_omega_low(math::log(freqMin))
                        , log_omega_step((math::log(freqMax) - log_omega_low) / scalar_X(numFreqSamples - 1))
                    {
                    }

                    HOST_DEVICE_INLINE scalar_X operator()(int const ID)
                    {
                        return math::exp(logFrequency(ID));
                    }

                    HOST_INLINE scalar_X get(int const ID)
                    {
                        return operator()(ID);
                    }

                private:
                    HOST_DEVICE_INLINE scalar_X logFrequency(int const ID) const
                    {
                        return log_omega_low + (scalar_X(ID)) * log_omega_step;
                    }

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

                HOST_INLINE
                std::string toParameterString(void)
                {
                    std::string params = std::string("log\t");
                    params += std::to_string(numFreqSamples) + "\t";
                    params += std::to_string(SI::freqMin) + "\t";
                    params += std::to_string(SI::freqMax) + "\t";
                    return params;
                }

            }
        }
    }
}
