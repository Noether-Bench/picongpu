#pragma once

#include "plasmasim/particles/InitOperators.hpp"

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
            SpeciesDensityInit<speciesProfiles::Flat, placement::WideLattice, CODE_Electrons>,
            SpeciesDensityInit<speciesProfiles::Flank, placement::FixedOffset, CODE_Electrons>,
            SpeciesDensityInit<speciesProfiles::Ramp, placement::WideLattice, CODE_Electrons>,
            SpeciesDensityInit<speciesProfiles::Shell, placement::FixedOffset, CODE_Ions>,
            SpeciesDensityInit<speciesProfiles::Blob, placement::WideLattice, CODE_Ions>,
            SpeciesDensityInit<speciesProfiles::Jet, placement::FixedOffset, CODE_Electrons>,
            SpeciesDensityInit<speciesProfiles::SharpJet, placement::WideLattice, CODE_Ions>,
            SpeciesDensityInit<speciesProfiles::Sparse, placement::WideLattice, CODE_Electrons>,
            Manipulate<manipulators::AddFlow, CODE_Electrons>,
            Manipulate<manipulators::AssignFlow, CODE_Ions>,
            Manipulate<manipulators::ChargeTwo, CODE_Ions>>;
    }
}
