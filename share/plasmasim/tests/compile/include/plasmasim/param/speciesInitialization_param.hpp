

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
            SpeciesDensityInit<speciesProfiles::UniformProfile, placement::ScatterInCellAndWeight, CODE_Electrons>,
            Manipulate<manipulators::ThinOut, CODE_Electrons>,
            Manipulate<manipulators::AddAnisotropicTemperature, CODE_Electrons>>;

    }
}
