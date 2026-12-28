

#pragma once

#include <plasmasim/run_types.hpp>

namespace plasmasim
{
#ifndef PARAM_FLOAT_MODE
#    define PARAM_FLOAT_MODE floatPrecision
#endif
    namespace precisionPlasmaSim = PARAM_FLOAT_MODE;

    namespace sqrtPrecision = precisionPlasmaSim;
    namespace expPrecision = precisionPlasmaSim;
    namespace trigPrecision = precisionPlasmaSim;


}

#include "plasmasim/dimless/precision_scaled.hpp"
