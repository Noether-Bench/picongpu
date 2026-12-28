

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
#ifdef PARAM_LONE_PARTICLE
            SpeciesDensityInit<speciesProfiles::ArbitraryFormulaProfile, placement::FixedOffset, CODE_Electrons>,
#else
            SpeciesDensityInit<speciesProfiles::GaussianBlob, placement::Random, CODE_Electrons>,
#endif
            Manipulate<manipulators::SetYDriftReverse, CODE_Electrons>>;

    }
}
