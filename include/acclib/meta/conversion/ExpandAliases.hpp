
#pragma once

#include "acclib/meta/LookupKeyByAlias.hpp"
#include "acclib/meta/MetaListLib.hpp"
#include "acclib/meta/LookupFailurePolicies.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<
        typename T_TypeSequence,
        typename T_TypeListLookup,
        typename T_MissingAliasPolicy = faultPolicies::ThrowMissingValue>
    struct ExpandAliases
    {
        using TypeSequence = T_TypeSequence;
        using TypeListLookup = T_TypeListLookup;
        using MissingAliasPolicy = T_MissingAliasPolicy;

        template<typename T_TagKey>
        using LookupKeyByAliasFn =
            typename LookupKeyByAlias<TypeListLookup, T_TagKey, MissingAliasPolicy>::type;

        using type = mp_transform<LookupKeyByAliasFn, TypeSequence>;
    };

}
