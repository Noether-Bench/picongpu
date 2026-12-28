
#pragma once

#include <acclib/meta/MetaListLib.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace traits
        {
            template<typename T_ParticleGroup, typename T_Scheme>
            struct SpeciesSuitableForSolver
            {
                using type = acclib::mp_bool<true>;
            };

        }
    }
}
