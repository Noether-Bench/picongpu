
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/traits/AtomicNumberResolver.hpp"

#include <acclib/particles/memory/frames/ParticleBatch.hpp>
#include <acclib/static_assert.hpp>
#include <acclib/traits/FlagTypeLookup.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

namespace plasmasim
{
    namespace traits
    {
        template<typename T_ParticleGroup>
        struct ScreenedChargeTrait
        {
            using ResolvedSpecies = T_ParticleGroup;
            using PageType = typename ResolvedSpecies::PageType;

            using hasScreenedChargeFlag = typename FlagPresence<PageType, screenedCharges<>>::type;
            ACCLIB_CASSERT_MSG(
                No_screened_charge_defined_for_this_species,
                hasScreenedChargeFlag::value == true);

            using ResolvedScreenedChargeFlag =
                typename acclib::traits::FlagTypeLookup<PageType, screenedCharges<>>::type;
            using type = typename acclib::traits::AliasUnwrap<ResolvedScreenedChargeFlag>::type;

            static constexpr int protonsPerAtom
                = static_cast<int>(plasmasim::traits::AtomicNumberResolver<ResolvedSpecies>::type::protonCount);
            static constexpr int dimensionCount = type::dim;
            ACCLIB_CASSERT_MSG(
                __The_given_number_of_effective_atomic_numbers_Z_eff_should_be_exactly_the_proton_number_of_the_species__,
                dimensionCount == protonsPerAtom);
        };
    }
}
