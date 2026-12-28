
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/traits/FlagTypeLookup.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

namespace plasmasim
{
    namespace traits
    {
        template<typename T_ParticleGroup>
        struct GetShape
        {
            using type = typename acclib::traits::AliasUnwrap<
                typename acclib::traits::FlagTypeLookup<typename T_ParticleGroup::PageType, shape<>>::type>::type;
        };

    }

}
