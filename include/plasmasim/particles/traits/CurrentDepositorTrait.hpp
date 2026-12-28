
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/traits/FlagTypeLookup.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

namespace plasmasim
{
    namespace traits
    {
        template<typename T_ParticleGroup>
        struct CurrentDepositorTrait
        {
            using type = typename acclib::traits::AliasUnwrap<
                typename acclib::traits::FlagTypeLookup<typename T_ParticleGroup::PageType, current<>>::type>::type;
        };
    }

}
