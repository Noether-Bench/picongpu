
#pragma once

#include "acclib/math/vector/Vector.hpp"

#include <cstdint>

#include "acclib/math/vector/compile-time/Vector.hpp"

namespace acclib
{
    namespace math
    {
        namespace CT
        {
            template<int... T_constants>
            using Int = CT::Vector<std::integral_constant<int, T_constants>...>;

            template<uint32_t dim, int val>
            struct make_IntFilled;

            template<int val>
            struct make_IntFilled<1u, val>
            {
                using type = Int<val>;
            };

            template<int val>
            struct make_IntFilled<2u, val>
            {
                using type = Int<val, val>;
            };

            template<int val>
            struct make_IntFilled<3u, val>
            {
                using type = Int<val, val, val>;
            };

        }
    }

    namespace math
    {
        namespace CT
        {
            template<size_t... T_constants>
            using SizeVector = CT::Vector<std::integral_constant<size_t, T_constants>...>;
        }
    }

    namespace math
    {
        namespace CT
        {
            template<uint32_t... T_constants>
            using UInt32 = CT::Vector<std::integral_constant<uint32_t, T_constants>...>;
        }
    }

    namespace math
    {
        namespace CT
        {
            template<uint64_t... T_constants>
            using UInt64 = CT::Vector<std::integral_constant<uint64_t, T_constants>...>;
        }
    }
}
