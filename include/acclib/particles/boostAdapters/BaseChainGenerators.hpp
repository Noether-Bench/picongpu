
#pragma once

#include "acclib/particles/memory/frames/NullPage.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<class list_>
    struct BaseChain;

    template<class Child1, class Child2>
    class BaseChainNode
        : public Child1
        , public Child2
    {
    };


    template<class Head, class Vec, bool isListEmpty = mp_empty<Vec>::value>
    struct TypelistBaseChain;

    template<class Head, class Vec>
    struct TypelistBaseChain<Head, Vec, false>
    {
        using type = BaseChainNode<Head, typename BaseChain<Vec>::type>;
    };

    template<template<class> class Head, class Vec>
    struct TypelistBaseChain<Head<acclib::NullPage>, Vec, false>
    {
        using type = Head<typename BaseChain<Vec>::type>;
    };

    template<class Head, class Vec>
    struct TypelistBaseChain<Head, Vec, true>
    {
        using type = Head;
    };

    template<typename typeList_>
    struct BaseChain
    {
        using type = typename TypelistBaseChain<mp_front<typeList_>, mp_pop_front<typeList_>>::type;
    };

}
