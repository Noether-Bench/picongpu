
#pragma once

#include "acclib/meta/conversion/ListOfTypes.hpp"
#include "acclib/meta/conversion/WrapInList.hpp"

#include <boost/mpl/empty.hpp>
#include <boost/mpl/front.hpp>
#include <boost/mpl/remove.hpp>
#include <boost/mpl/size.hpp>

namespace acclib
{

    template<typename T_ItemList, bool T_hasNoItems = mp_empty<T_ItemList>::value>
    struct Unique
    {
        using Front = mp_front<T_ItemList>;
        using Tail = mp_remove<T_ItemList, Front>;
        using DistinctTail = typename Unique<Tail>::type;
        using type = MakeList_t<Front, DistinctTail>;
    };

    template<typename T_ItemList>
    struct Unique<T_ItemList, true>
    {
        using type = MakeList_t<>;
    };


    template<typename T_ItemList>
    using Distinct_t = typename Unique<T_ItemList>::type;

    template<typename T_ItemList>
    static constexpr bool isUnique = (mp_size<T_ItemList>::value == mp_size<Distinct_t<T_ItemList>>::value);

}
