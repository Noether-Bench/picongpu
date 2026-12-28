
#pragma once

#include <type_traits>

namespace acclib
{
    namespace traits
    {
        template<template<typename...> class T_Ancestor, typename T_Descendant>
        struct InheritsTemplateOf
        {
            template<typename... T_Args>
            static constexpr std::true_type test(T_Ancestor<T_Args...> const*);
            static constexpr std::false_type test(...);
            using type = decltype(test(std::declval<T_Descendant*>()));
        };

        template<template<typename...> class T_Ancestor, typename T_Descendant>
        using InheritsTemplateOf_t = typename InheritsTemplateOf<T_Ancestor, T_Descendant>::type;

    }
}
