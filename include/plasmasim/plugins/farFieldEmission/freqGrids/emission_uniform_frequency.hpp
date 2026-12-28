
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/farFieldEmission/param.hpp"

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            namespace uniform_frequencies
            {
                class FrequencyFunctor
                {
                public:
                    FrequencyFunctor(void) = default;

                    HOST_DEVICE_INLINE scalar_X operator()(int const ID)
                    {
                        return freq_min + scalar_X(ID) * omega_step;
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

            }
        }
    }
}
