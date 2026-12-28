
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/traits/AtomicNumberResolver.hpp"

#include <acclib/algorithms/TypeConvert.hpp>
#include <acclib/static_assert.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/TagPresence.hpp>

namespace plasmasim::traits::attribute
{
    template<typename T_ParticleRef>
    HOST_DEVICE_INLINE scalar_X ionLevelOf(T_ParticleRef const& particle)
    {
        constexpr bool carriesBoundElectrons = acclib::traits::TagPresence<T_ParticleRef, heldElectrons>::type::value;
        ACCLIB_CASSERT_MSG(
            Fixed_level_needs_bound_electrons,
            carriesBoundElectrons);

        using HasElementFlag = typename acclib::traits::FlagPresence<T_ParticleRef, protonNumbers<>>::type;
        ACCLIB_CASSERT_MSG_TYPE(
            Bound_electrons_need_element_flag,
            T_ParticleRef,
            HasElementFlag::value);
        scalar_X const protonsPerAtom = plasmasim::traits::AtomicNumberResolver<T_ParticleRef>::type::protonCount;
        return protonsPerAtom - particle[heldElectrons_];
    }
}
