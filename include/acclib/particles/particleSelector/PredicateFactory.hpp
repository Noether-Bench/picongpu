

#pragma once

#include "acclib/meta/conversion/ListOfTypes.hpp"
#include "acclib/particles/boostAdapters/BaseChainGenerators.hpp"
#include "acclib/particles/memory/frames/NullPage.hpp"
#include "acclib/particles/particleSelector/system/TruePredicate.hpp"

namespace acclib
{
    template<typename CustomPredicateList = mp_list<NullPage>>
    class PredicateFactory
    {
    public:
        using PredicateType = typename BaseChain<MakeList_t<CustomPredicateList, TruePredicate>>::type;
    };
}
