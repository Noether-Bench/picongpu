
#pragma once

#include "acclib/meta/conversion/DropFromList.hpp"
#include "acclib/meta/conversion/ExpandAliases.hpp"
#include "acclib/meta/LookupFailurePolicies.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_TypeListSrc, typename T_TypeListToDrop>
    struct ExpandAndDropFromList
    {
        using TypeListSrc = T_TypeListSrc;
        using TypeListToDrop = T_TypeListToDrop;
        using ExpandedListToDrop =
            typename ExpandAliases<TypeListToDrop, TypeListSrc, faultPolicies::ReturnValue>::type;
        using type = typename DropFromList<TypeListSrc, ExpandedListToDrop>::type;
    };

}
