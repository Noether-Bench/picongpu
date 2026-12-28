

#pragma once

#include "plasmasim/algorithms/ShapeWeightedTrilinear.hpp"
#include "plasmasim/algorithms/FieldGather.hpp"
#include "plasmasim/fields/depositionScheme/Solver_iface.hpp"
#include "plasmasim/particles/shapes.hpp"

namespace plasmasim
{
    using SelectedShape = particles::shapes::NGP;

    using SelectedFieldInterp = FieldGather<SelectedShape, ShapeWeightedTrilinear>;

    using SelectedCurrentSolver = currentDeposit::ChargeConserving<SelectedShape>;

    using SelectedPusher = particles::mover::RotatePusher;

}
