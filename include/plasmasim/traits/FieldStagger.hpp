
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    namespace traits
    {
        template<typename T_CellKind, typename T_GridQuantity, uint32_t T_spaceDims = spatialDims>
        struct FieldStagger;

    }
}
