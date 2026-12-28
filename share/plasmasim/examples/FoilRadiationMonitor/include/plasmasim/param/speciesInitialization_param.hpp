

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
            SpeciesDensityInit<speciesProfiles::GaussianBlob, placement::Random, CODE_Electrons>,
            Manipulate<manipulators::SetXYFlow, CODE_Electrons>>;

    }
}
