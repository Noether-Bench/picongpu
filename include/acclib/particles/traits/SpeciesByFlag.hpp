
#pragma once

#include "acclib/traits/FlagPresence.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace particles
    {
        namespace traits
        {
            template<typename T_TypeSequence, typename T_FlagKind>
            struct SpeciesByFlag
            {
                template<typename T_ParticleGroup>
                using FlagPresence = typename ::acclib::traits::FlagPresence<typename T_ParticleGroup::PageType, T_FlagKind>::type;

                using type = mp_copy_if<T_TypeSequence, FlagPresence>;
            };

        }
    }
}
