
#pragma once

#include "Vector.hpp"

namespace acclib
{
    namespace math
    {
        template<uint32_t dim>
        using SizeVector = Vector<size_t, dim>;
    }

    namespace math
    {
        template<uint32_t dim>
        using UInt32 = Vector<uint32_t, dim>;
    }

    namespace math
    {
        template<uint32_t dim>
        using UInt64 = Vector<uint64_t, dim>;
    }
}
