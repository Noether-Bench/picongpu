

#pragma once

#include "plasmasim/algorithms/ShapeWeightedTrilinear.hpp"
#include "plasmasim/algorithms/FieldGather.hpp"
#include "plasmasim/fields/depositionScheme/Solver_iface.hpp"
#include "plasmasim/particles/shapes.hpp"

namespace plasmasim
{
#ifndef PARAM_CHARGE_SHAPE
#    define PARAM_CHARGE_SHAPE TSC
#endif
    using SelectedShape = particles::shapes::PARAM_CHARGE_SHAPE;

    using SelectedFieldInterp = FieldGather<SelectedShape, ShapeWeightedTrilinear>;

#ifndef PARAM_DEPOSITSOLVER
#    define PARAM_DEPOSITSOLVER ChargeConserving<SelectedShape>
#endif
    using SelectedCurrentSolver = currentDeposit::PARAM_DEPOSITSOLVER;

#ifndef PARAM_PARTICLE_MOVER
#    define PARAM_PARTICLE_MOVER RotatePusher
#endif

#ifndef PARAM_COMPOSITE_MOVER
#    define PARAM_COMPOSITE_MOVER 0
#endif

#if PARAM_COMPOSITE_MOVER
#    define SELECTED_MOVER                                                                                                    \
        particles::mover::Composite<                                                                                 \
            particles::mover::Vay,                                                                                   \
            particles::mover::PARAM_PARTICLE_MOVER,                                                                  \
            particles::mover::TimedSwitchFunctor<10>>
#else
#    define SELECTED_MOVER particles::mover::PARAM_PARTICLE_MOVER
#endif

    using SelectedPusher = SELECTED_MOVER;

}
