

#pragma once

#include "plasmasim/algorithms/ShapeWeightedTrilinear.hpp"
#include "plasmasim/algorithms/FieldGather.hpp"
#include "plasmasim/fields/depositionScheme/Solver_iface.hpp"
#include "plasmasim/particles/shapes.hpp"

#ifndef PARAM_DEPOSITSOLVER
#    define PARAM_DEPOSITSOLVER EZ
#endif

namespace plasmasim
{
    using SelectedShape = particles::shapes::CIC;

    using SelectedFieldInterp = FieldGather<SelectedShape, ShapeWeightedTrilinear>;

    using SelectedCurrentSolver = currentDeposit::PARAM_DEPOSITSOLVER<SelectedShape>;

    using SelectedPusher = particles::mover::Free;

}
