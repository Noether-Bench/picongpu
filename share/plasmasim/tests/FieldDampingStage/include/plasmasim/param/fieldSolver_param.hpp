

#pragma once

#include "plasmasim/fields/EmFieldSolver/SolverList_iface.hpp"

#include <boost/preprocessor/punctuation/comma.hpp>

namespace plasmasim
{
    namespace fields
    {

#ifndef PARAM_MAXWELL_SCHEME
#    define ACTIVE_MAXWELL_SOLVER Yee
#else
#    define ACTIVE_MAXWELL_SOLVER PARAM_MAXWELL_SCHEME
#endif
        using FieldUpdater = emSchemes::ACTIVE_MAXWELL_SOLVER;

    }
}
