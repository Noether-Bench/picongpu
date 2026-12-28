
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/traits/FlagTypeLookup.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

namespace plasmasim
{
    namespace traits
    {
        namespace detail
        {
            value_slot(scalar_X, DefaultDensityScale, 1.0);
        }

        template<typename T_ParticleGroup>
        struct DensityScaleTrait
        {
            using PageType = typename T_ParticleGroup::PageType;
            using hasDensityScale = typename FlagPresence<PageType, relativeDensity<>>::type;
            using DensityScaleOfSpecies = typename acclib::traits::AliasUnwrap<
                typename acclib::traits::FlagTypeLookup<PageType, relativeDensity<>>::type>::type;

            using type = acclib::mp_if<hasDensityScale, DensityScaleOfSpecies, detail::DefaultDensityScale>;
        };

    }
}
