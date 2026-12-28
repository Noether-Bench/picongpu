
#pragma once

#include "acclib/math/math.hpp"
#include "acclib/types.hpp"

#include <cfloat>
#include <cmath>

namespace acclib
{
    namespace math
    {
        template<>
        struct SinCos<float, float, float>
        {
            using result = void;

            HOST_DEVICE_INLINE void operator()(float arg, float& sinResult, float& cosineOut)
            {
#if defined(_MSC_VER) && !defined(__CUDA_ARCH__)
                sinResult = acclib::math::sin(arg);
                cosineOut = acclib::math::cos(arg);
#else
                ::sincosf(arg, &sinResult, &cosineOut);
#endif
            }
        };

        template<>
        struct SinOverArg<float>
        {
            using result = float;

            HOST_DEVICE_INLINE float operator()(float const& value)
            {
                if(acclib::math::abs(value) < FLT_EPSILON)
                    return 1.0f;
                else
                    return acclib::math::sin(value) / value;
            }
        };

    }

    namespace math
    {
        template<>
        struct SinCos<double, double, double>
        {
            using result = void;

            HOST_DEVICE_INLINE void operator()(double arg, double& sinResult, double& cosineOut)
            {
#if defined(_MSC_VER) && !defined(__CUDA_ARCH__)
                sinResult = acclib::math::sin(arg);
                cosineOut = acclib::math::cos(arg);
#else
                ::sincos(arg, &sinResult, &cosineOut);
#endif
            }
        };

        template<>
        struct SinOverArg<double>
        {
            using result = double;

            HOST_DEVICE_INLINE double operator()(double const& value)
            {
                if(acclib::math::abs(value) < DBL_EPSILON)
                    return 1.0;
                else
                    return acclib::math::sin(value) / value;
            }
        };

    }
}
