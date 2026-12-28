

#pragma once

#include "plasmasim/fields/EmFieldSolver/SolverList_iface.hpp"

#ifndef PARAM_SUBCYCLING_ON
#    define PARAM_SUBCYCLING_ON 0
#endif

#ifndef PARAM_MAXWELL_SCHEME
#    define PARAM_MAXWELL_SCHEME Yee
#endif

#if PARAM_SUBCYCLING_ON
#    define SELECTED_MAXWELL_SCHEME emSchemes::SubCycleSolver<emSchemes::PARAM_MAXWELL_SCHEME, 5>
#else
#    define SELECTED_MAXWELL_SCHEME emSchemes::PARAM_MAXWELL_SCHEME
#endif

namespace plasmasim
{
    namespace fields
    {
        using FieldUpdater = SELECTED_MAXWELL_SCHEME;

    }
}
