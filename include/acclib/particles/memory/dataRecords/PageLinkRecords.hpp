
#pragma once

#include "acclib/particles/memory/dataRecords/Pointer.hpp"
#include "acclib/types.hpp"

#include <boost/mpl/placeholders.hpp>

namespace acclib
{
    template<typename T_Item = boost::mpl::_1>
    struct PreviousPagePtr
    {
        ACCLIB_ALIGN(previousPage, Pointer<T_Item>);
    };

    template<typename T_Item = boost::mpl::_1>
    struct NextPagePtr
    {
        ACCLIB_ALIGN(nextPage, Pointer<T_Item>);
    };

}
