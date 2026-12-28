

#pragma once

#include "plasmasim/algorithms/ShapeWeightedTrilinear.hpp"
#include "plasmasim/algorithms/FieldGather.hpp"
#include "plasmasim/fields/depositionScheme/Solver_iface.hpp"
#include "plasmasim/particles/shapes.hpp"

namespace plasmasim
{
    using SelectedShape = particles::shapes::CIC;

    using SelectedFieldInterp = FieldGather<SelectedShape, ShapeWeightedTrilinear>;

    using SelectedCurrentSolver = currentDeposit::ChargeConserving<SelectedShape>;

#ifndef PARAM_PARTICLE_MOVER
#    define PARAM_PARTICLE_MOVER RotatePusher
#endif
    using SelectedPusher = particles::mover::PARAM_PARTICLE_MOVER;

}
