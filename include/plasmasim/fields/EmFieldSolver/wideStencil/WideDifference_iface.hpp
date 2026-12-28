
#pragma once

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace highOrder
            {
                template<uint32_t T_stencilWidth>
                struct Forward;

                template<uint32_t T_stencilWidth>
                struct Backward;

            }
        }
    }
}
