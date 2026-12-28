
#pragma once

#include "acclib/algorithms/math/IntegerPower.hpp"
#include "acclib/algorithms/math/CylinderFunctions.hpp"
#include "acclib/algorithms/math/Constants.hpp"
#include "acclib/math/math.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace math
    {
        template<typename Operand1, typename Operand2>
        struct Cross;

        template<typename T1, typename T2>
        HOST_DEVICE_INLINE typename Cross<T1, T2>::result cross(const T1& value, const T2& value2)
        {
            return Cross<T1, T2>()(value, value2);
        }
    }

    namespace math
    {
        template<typename Operand1, typename Operand2>
        struct Dot;

        template<typename T1, typename T2>
        HOST_DEVICE_INLINE typename Dot<T1, T2>::result dot(const T1& value, const T2& value2)
        {
            return Dot<T1, T2>()(value, value2);
        }
    }

    namespace math
    {
        template<typename Type>
        struct EuclidNorm;

        template<typename T1>
        HOST_DEVICE_INLINE typename EuclidNorm<T1>::result euclideanNorm(const T1& value)
        {
            return EuclidNorm<T1>()(value);
        }

        template<typename Type>
        struct EuclidNormSq;

        template<typename T1>
        HOST_DEVICE_INLINE typename EuclidNormSq<T1>::result euclideanNormSq(const T1& value)
        {
            return EuclidNormSq<T1>()(value);
        }
    }
}

namespace acclib
{
    namespace math
    {
        template<typename Type>
        struct Magnitude;

        template<typename T1>
        HOST_DEVICE_INLINE typename Magnitude<T1>::result norm(const T1& value)
        {
            return Magnitude<T1>()(value);
        }
    }
}

#include "acclib/algorithms/math/precision/Magnitude.hpp"

namespace acclib
{
    namespace math
    {
        template<typename Type>
        struct FractionalSplit;

        template<typename T>
        HOST_DEVICE_INLINE typename FractionalSplit<T>::result modf(T value, T* integralPart)
        {
            return FractionalSplit<T>()(value, integralPart);
        }

    }
}

#include "acclib/algorithms/math/precision/FractionalSplit.hpp"

namespace acclib
{
    namespace math
    {
        template<typename Type>
        struct CeilToInt;

        template<typename Type>
        struct FloorToInt;

        template<typename Type>
        struct RoundToInt;

        template<typename T1>
        HOST_DEVICE_INLINE typename CeilToInt<T1>::result ceil_to_int(T1 value)
        {
            return CeilToInt<T1>()(value);
        }

        template<typename T1>
        HOST_DEVICE_INLINE typename FloorToInt<T1>::result floor_to_int(T1 value)
        {
            return FloorToInt<T1>()(value);
        }

        template<typename T1>
        HOST_DEVICE_INLINE typename RoundToInt<T1>::result round_to_int(T1 value)
        {
            return RoundToInt<T1>()(value);
        }

    }
}

#include "acclib/algorithms/math/precision/FloatingPointQueries.hpp"

namespace acclib
{
    namespace math
    {
        template<typename ArgType, typename SineOut, typename CosineOut>
        struct SinCos;

        template<typename Type>
        struct SinOverArg;

        template<typename ArgType, typename SineOut, typename CosineOut>
        HOST_DEVICE_INLINE typename SinCos<ArgType, SineOut, CosineOut>::result sincos(
            ArgType arg,
            SineOut& sinResult,
            CosineOut& cosineOut)
        {
            return SinCos<ArgType, SineOut, CosineOut>()(arg, sinResult, cosineOut);
        }

        template<typename T1>
        HOST_DEVICE_INLINE typename SinOverArg<T1>::result sinOverArg(const T1& value)
        {
            return SinOverArg<T1>()(value);
        }

    }
}

#include "acclib/algorithms/math/precision/Trigonometry.hpp"
