

#pragma once

#include "acclib/types.hpp"

#include <cmath>
#include <limits>

namespace acclib
{
    namespace math
    {
        template<>
        struct CeilToInt<float>
        {
            using result = int;

            HOST_DEVICE_INLINE result operator()(float value)
            {
#if (ACCLIB_DEVICE_COMPILE == 1)
                return ::__float2int_ru(value);
#else
                return static_cast<int>(ceil(value));
#endif
            }
        };

        template<>
        struct FloorToInt<float>
        {
            using result = int;

            HOST_DEVICE_INLINE result operator()(float value)
            {
#if (ACCLIB_DEVICE_COMPILE == 1)
                return ::__float2int_rd(value);
#else
                return static_cast<int>(floor(value));
#endif
            }
        };

        template<>
        struct RoundToInt<float>
        {
            using result = int;

            HOST_DEVICE_INLINE result operator()(float value)
            {
#if (ACCLIB_DEVICE_COMPILE == 1)
                return ::__float2int_rn(value);
#else
                if(value < 0.0f)
                    return -(*this)(-value);
                float wholePart;
                float fractionalPart = std::modf(value, &wholePart);
                auto res = static_cast<int>(wholePart);
                if(fractionalPart > 0.5f + std::numeric_limits<float>::epsilon())
                {
                    res = res + 1;
                }
                else if(!(fractionalPart < 0.5f - std::numeric_limits<float>::epsilon()))
                {
                    res = (res + 1) & ~1;
                }
                return res;
#endif
            }
        };

    }

    namespace math
    {
        template<>
        struct CeilToInt<double>
        {
            using result = int;

            HOST_DEVICE_INLINE result operator()(double value)
            {
#if (ACCLIB_DEVICE_COMPILE == 1)
                return ::__double2int_ru(value);
#else
                return static_cast<int>(ceil(value));
#endif
            }
        };

        template<>
        struct FloorToInt<double>
        {
            using result = int;

            HOST_DEVICE_INLINE result operator()(double value)
            {
#if (ACCLIB_DEVICE_COMPILE == 1)
                return ::__double2int_rd(value);
#else
                return static_cast<int>(floor(value));
#endif
            }
        };

        template<>
        struct RoundToInt<double>
        {
            using result = int;

            HOST_DEVICE_INLINE result operator()(double value)
            {
#if (ACCLIB_DEVICE_COMPILE == 1)
                return ::__double2int_rn(value);
#else
                if(value < 0.0)
                    return -(*this)(-value);
                double wholePart;
                double fractionalPart = std::modf(value, &wholePart);
                auto res = static_cast<int>(wholePart);
                if(fractionalPart > 0.5 + std::numeric_limits<double>::epsilon())
                {
                    res = res + 1;
                }
                else if(!(fractionalPart < 0.5 - std::numeric_limits<double>::epsilon()))
                {
                    res = (res + 1) & ~1;
                }
                return res;
#endif
            }
        };


    }
}
