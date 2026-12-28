

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
            SpeciesDensityInit<speciesProfiles::UniformProfile, placement::Quiet, CODE_Electrons>,
            Derive<CODE_Electrons, CODE_Ions>,
            Manipulate<manipulators::SetXFlowPositive, CODE_Ions, filter::FirstQuarterYFilter>,
            Manipulate<manipulators::SetXFlowNegative, CODE_Ions, filter::CentralHalfYFilter>,
            Manipulate<manipulators::SetXFlowPositive, CODE_Ions, filter::LastQuarterYFilter>,
            Manipulate<manipulators::SetXFlowPositive, CODE_Electrons, filter::FirstQuarterYFilter>,
            Manipulate<manipulators::SetXFlowNegative, CODE_Electrons, filter::CentralHalfYFilter>,
            Manipulate<manipulators::SetXFlowPositive, CODE_Electrons, filter::LastQuarterYFilter>,
            Manipulate<manipulators::ApplyThermalSpread, CODE_Electrons>>;

    }
}
