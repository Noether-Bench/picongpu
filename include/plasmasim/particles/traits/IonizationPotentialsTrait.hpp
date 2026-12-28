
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
        struct IonizationPotentialsTrait
        {
            using ResolvedSpecies = T_ParticleGroup;
            using PageType = typename ResolvedSpecies::PageType;

            using hasIonizationPotentials = typename FlagPresence<PageType, bindingEnergies<>>::type;
            ACCLIB_CASSERT_MSG(
                No_ionization_potentials_are_defined_for_this_species,
                hasIonizationPotentials::value == true);

            using ResolvedIonizationPotentialFlag =
                typename acclib::traits::FlagTypeLookup<PageType, bindingEnergies<>>::type;
            using type = typename acclib::traits::AliasUnwrap<ResolvedIonizationPotentialFlag>::type;

            static constexpr int protonsPerAtom
                = static_cast<int>(plasmasim::traits::AtomicNumberResolver<ResolvedSpecies>::type::protonCount);
            static constexpr int dimensionCount = type::dim;
            ACCLIB_CASSERT_MSG(
                __The_given_number_of_ionization_energies_should_be_exactly_the_proton_number_of_the_species__,
                dimensionCount == protonsPerAtom);
        };
    }

}
