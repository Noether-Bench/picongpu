

#pragma once

#include "VectorAliases.hpp"
#include "plasmasim/plugins/farFieldEmission/param.hpp"

#include <iostream>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            HOST_INLINE void validateConfiguration(void)
            {
                using namespace parameters;
                std::cout << " checking efficiency of farFieldEmission code: ";
                if(emission_sampling::num_freq_samples % emission_sampling::omega_per_block == 0)
                    std::cout << "OK" << std::endl;
                else
                    std::cout << "better use power of two for num_freq_samples" << std::endl;
            }

        }
    }
}
