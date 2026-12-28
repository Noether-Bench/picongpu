
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/differenceOps/DifferenceOp_iface.hpp"

#include <cstdint>

namespace plasmasim::fields::finiteDiff::traits
{
    template<typename T_Difference, uint32_t T_axisIdx>
    struct DifferenceFunctor;
}
