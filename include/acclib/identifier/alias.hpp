
#pragma once

#include "acclib/identifier/identifier.hpp"
#include "acclib/preprocFunctions.hpp"
#include "acclib/traits/AliasUnwrap.hpp"
#include "acclib/types.hpp"

#include <string>
#include <type_traits>

namespace acclib
{
    identifier(acclib_void, );
    identifier(acclib_isAlias, );
}

#define alias(name)                                                                                                   \
    template<typename T_Item = acclib::acclib_void, typename T_AliasTag = acclib::acclib_isAlias>                          \
    struct name                                                                                                       \
    {                                                                                                                 \
        static std::string getName()                                                                                  \
        {                                                                                                             \
            return std::string(#name);                                                                                \
        }                                                                                                             \
    };                                                                                                                \
    constexpr name<> ACCLIB_JOIN(name, _)

namespace acclib
{
    namespace traits
    {
        template<template<typename, typename> class T_Wrapper, typename T_InnerType>
        struct AliasUnwrap<T_Wrapper<T_InnerType, acclib::acclib_isAlias>>
        {
            using type = mp_if<
                std::is_same<T_InnerType, typename AliasUnwrap<T_InnerType>::type>,
                T_InnerType,
                typename AliasUnwrap<T_InnerType>::type>;
        };

    }
}
