
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/transitionEmission/param.hpp"

namespace plasmasim
{
    namespace plugins
    {
        namespace transitionEmission
        {
            namespace uniformFrequencies
            {
                class FrequencyFunctor
                {
                public:
                    FrequencyFunctor(void) = default;

                    HOST_DEVICE_INLINE scalar_X operator()(int const ID)
                    {
                        return freqMin + scalar_X(ID) * omegaStep;
                    }

                    HOST_INLINE scalar_X get(int const ID)
                    {
                        return operator()(ID);
                    }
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
                    std::string params = std::string("lin\t");
                    params += std::to_string(numFreqSamples) + "\t";
                    params += std::to_string(SI::freqMin) + "\t";
                    params += std::to_string(SI::freqMax) + "\t";
                    return params;
                }

            }
        }
    }
}
