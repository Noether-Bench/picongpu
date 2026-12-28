
#pragma once

namespace plasmasim

{
    constexpr scalar_X REFERENCE_DENSITY
        = scalar_X(SI::REFERENCE_DENSITY_SI * sim.unit.length() * sim.unit.length() * sim.unit.length());
}

#include "plasmasim/particles/speciesProfiles/profiles.hpp"
