
#pragma once


#include "acclib/types.hpp"
#ifndef NDEBUG
#    include "acclib/static_assert.hpp"
#endif

#include <concepts>
#include <cstdint>

namespace acclib::math
{
    template<typename T_Item, std::unsigned_integral T_Power = uint32_t>
    HOST_DEVICE_INLINE constexpr T_Item constPow(T_Item base, T_Power exp) noexcept
    {
        T_Item result{1};
        while(exp > 0)
        {
            if(exp & 1)
            {
                result *= base;
            }

            base *= base;
            exp >>= 1;
        }
        return result;
    }

    namespace test
    {
#ifndef NDEBUG
        ACCLIB_CASSERT_MSG(
            FAIL_exponentCase_base2_exp0,
            constPow(static_cast<uint32_t>(2u), static_cast<uint32_t>(0u)) == static_cast<uint32_t>(1u));
        ACCLIB_CASSERT_MSG(
            FAIL_exponentCase_base2_exp1,
            constPow(static_cast<uint8_t>(2u), static_cast<uint8_t>(1u)) == static_cast<uint8_t>(2u));
        ACCLIB_CASSERT_MSG(
            FAIL_exponentCase_base4_exp4,
            constPow(static_cast<uint32_t>(4u), static_cast<uint8_t>(4u)) == static_cast<uint32_t>(256u));
        ACCLIB_CASSERT_MSG(FAIL_exponentCase_base2_exp2, constPow(2., static_cast<uint8_t>(2u)) == 4.);
#endif
    }

}
