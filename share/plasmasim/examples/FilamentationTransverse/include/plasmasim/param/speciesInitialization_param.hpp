

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
            SpeciesDensityInit<speciesProfiles::UniformProfile, placement::Quiet, CODE_Ions>,
            ModifyDerive<
                manipulators::binary::ReweightByDensity,
                CODE_Ions,
                CODE_Electrons>,
            Manipulate<manipulators::SetZFlowIons, CODE_Ions>,
            Manipulate<manipulators::SetZFlowElectrons, CODE_Electrons>,
            Manipulate<manipulators::ApplyThermalSpread, CODE_Electrons>>;

    }
}
