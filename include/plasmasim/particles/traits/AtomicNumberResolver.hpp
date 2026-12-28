
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/particles/memory/frames/ParticleBatch.hpp>
#include <acclib/static_assert.hpp>
#include <acclib/traits/FlagTypeLookup.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

namespace plasmasim::traits
{
    template<typename T_ParticleGroup>
    struct AtomicNumberResolver
    {
        using PageType = typename T_ParticleGroup::PageType;

        using hasAtomicNumberFlag = typename FlagPresence<PageType, protonNumbers<>>::type;
        ACCLIB_CASSERT_MSG(This_species_lacks_atomic_number_flag, hasAtomicNumberFlag::value == true);

        using ResolvedAtomicNumberFlag = typename acclib::traits::FlagTypeLookup<PageType, protonNumbers<>>::type;
        using type = typename acclib::traits::AliasUnwrap<ResolvedAtomicNumberFlag>::type;
    };
}
