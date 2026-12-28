

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
#if (PARAM_ENABLE_IONIZERS == 0)
            SpeciesDensityInit<speciesProfiles::Gaussian, placement::Random, CODE_Electrons>
#    if (PARAM_WITH_IONS == 1)
            ,
            Derive<CODE_Electrons, CODE_Ions>
#    endif
#else

            SpeciesDensityInit<speciesProfiles::Gaussian, placement::Random, CODE_Ions>,
            Manipulate<manipulators::SetNeutralChargeState, CODE_Ions>
#endif
            >;

    }
}
