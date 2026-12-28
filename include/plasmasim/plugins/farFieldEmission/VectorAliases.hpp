
#pragma once


#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/farFieldEmission/vector.hpp"

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            using vector_default = norm_vector<plasmasim::vec3_X, plasmasim::scalar_X>;
            using vector_single =   norm_vector<plasmasim::vec3_32, plasmasim::scalar_32>;
            using vector_double =   norm_vector<plasmasim::vec3_64, plasmasim::scalar_64>;
        }
    }
}
