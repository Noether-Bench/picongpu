

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
            SpeciesDensityInit<speciesProfiles::UniformProfile, placement::Random, CODE_Electrons>,
            Manipulate<manipulators::SetYDriftReverse, CODE_Electrons>>;

    }
}
