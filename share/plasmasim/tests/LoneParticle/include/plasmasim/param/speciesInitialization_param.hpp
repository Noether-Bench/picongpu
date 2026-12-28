

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
            SpeciesDensityInit<speciesProfiles::ArbitraryFormulaProfile, placement::FixedOffset, CODE_Electrons>,
            Manipulate<manipulators::SetXFlow, CODE_Electrons>>;

    }
}
