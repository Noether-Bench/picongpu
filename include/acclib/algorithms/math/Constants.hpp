

#pragma once

#include "acclib/types.hpp"

#include <numbers>

namespace acclib
{
    namespace math
    {
        template<typename T_Item>
        struct Pi
        {
            static constexpr T_Item value = std::numbers::pi_v<T_Item>;
            static constexpr T_Item doubleValue = static_cast<T_Item>(2.0) * value;
            static constexpr T_Item halfPi = value / static_cast<T_Item>(2.0);
            static constexpr T_Item quarterPi = value / static_cast<T_Item>(4.0);
            static constexpr T_Item twoInvPi = static_cast<T_Item>(2.0) * std::numbers::inv_pi_v<T_Item>;
        };

    }
}
