#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/traits/FlagTypeLookup.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

#include <string>

namespace plasmasim
{
    namespace traits
    {
        template<
            typename T_ParticleGroup,
            typename T_FlagKind,
            bool T_flagPresent = FlagPresence<typename T_ParticleGroup::PageType, T_FlagKind>::type::value>
        struct SpeciesFlagLabel
        {
            using ResolvedSpeciesFlag = typename acclib::traits::AliasUnwrap<
                typename acclib::traits::FlagTypeLookup<typename T_ParticleGroup::PageType, T_FlagKind>::type>::type;

            std::string operator()() const
            {
                GetPropertyTree<ResolvedSpeciesFlag> labelProperties;
                return labelProperties["name"].value;
            }
        };

        template<typename T_ParticleGroup, typename T_FlagKind>
        struct SpeciesFlagLabel<T_ParticleGroup, T_FlagKind, false>
        {
            std::string operator()() const
            {
                return "none";
            }
        };
    }
}
