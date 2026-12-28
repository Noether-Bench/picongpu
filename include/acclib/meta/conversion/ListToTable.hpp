
#pragma once

#include "acclib/types.hpp"

#include <boost/mpl/apply.hpp>

namespace acclib
{
    template<typename T_EntryList, typename T_PairMaker>
    struct ListToTable
    {
        template<typename X>
        using Op = typename boost::mpl::apply<T_PairMaker, X>::type;

        using PairList = mp_transform<Op, T_EntryList>;
        using type = mp_fold<PairList, mp_list<>, mp_map_insert>;
    };
}
