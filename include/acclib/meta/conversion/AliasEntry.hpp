
#pragma once

#include "acclib/identifier/alias.hpp"
#include "acclib/meta/RangePair.hpp"
#include "acclib/meta/conversion/SelfPair.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_Item>
    struct AliasEntry
    {
        using type = typename SelfPair<T_Item>::type;
    };

    template<template<typename, typename> class T_AliasTemplate, typename T_Item>
    struct AliasEntry<T_AliasTemplate<T_Item, acclib::acclib_isAlias>>
    {
        using type
            = acclib::meta::RangePair<T_AliasTemplate<acclib_void, acclib::acclib_isAlias>, T_AliasTemplate<T_Item, acclib::acclib_isAlias>>;
    };


}
