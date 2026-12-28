
#pragma once

namespace acclib::meta
{
    template<typename First, typename Second>
    struct RangePair
    {
        using first = First;
        using second = Second;
    };
}
