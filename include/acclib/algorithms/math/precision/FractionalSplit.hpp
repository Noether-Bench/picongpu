
#pragma once

#include "acclib/types.hpp"

#include <cmath>

namespace acclib
{
    namespace math
    {
        template<>
        struct FractionalSplit<float>
        {
            using result = float;

            HOST_DEVICE_INLINE float operator()(float value, float* integralPart)
            {
#if (ACCLIB_DEVICE_COMPILE == 1)
                return ::modff(value, integralPart);
#else
                return std::modf(value, integralPart);
#endif
            }
        };

    }

    namespace math
    {
        template<>
        struct FractionalSplit<double>
        {
            using result = double;

            HOST_DEVICE_INLINE double operator()(double value, double* integralPart)
            {
#if (ACCLIB_DEVICE_COMPILE == 1)
                return ::modf(value, integralPart);
#else
                return std::modf(value, integralPart);
#endif
            }
        };

    }
}
