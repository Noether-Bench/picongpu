
#pragma once

#include "acclib/traits/TagPresence.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace particles
    {
        namespace traits
        {
            template<typename T_TypeSequence, typename T_TagKey>
            struct SpeciesByIdentifier
            {
                template<typename T_ParticleGroup>
                using TagPresence =
                    typename ::acclib::traits::TagPresence<typename T_ParticleGroup::PageType, T_TagKey>::type;

                using type = mp_copy_if<T_TypeSequence, TagPresence>;
            };

        }
    }
}
