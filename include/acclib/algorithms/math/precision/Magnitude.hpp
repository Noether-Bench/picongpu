
#pragma once

#include "acclib/types.hpp"

#include <cmath>

namespace acclib
{
    namespace math
    {
        template<>
        struct Magnitude<float>
        {
            using result = float;

            HOST_DEVICE_INLINE float operator()(float const& value)
            {
                return value * value;
            }
        };
    }

    namespace math
    {
        template<>
        struct Magnitude<double>
        {
            using result = double;

            HOST_DEVICE_INLINE double operator()(double const& value)
            {
                return value * value;
            }
        };
    }
}
