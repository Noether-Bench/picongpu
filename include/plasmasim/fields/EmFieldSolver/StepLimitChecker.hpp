
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            template<typename T_FieldScheme, typename T_DeferTag = void>
            struct StepLimitChecker
            {
                scalar_X operator()() const;
            };

        }
    }
}
