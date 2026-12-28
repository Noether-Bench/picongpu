

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
            SpeciesDensityInit<speciesProfiles::ArbitraryFormulaProfile, placement::FixedOffset, CODE_Electrons>,
            Derive<CODE_Electrons, CODE_Positrons>,
            Manipulate<manipulators::SetFlow, CODE_Electrons>>;

    }
}
