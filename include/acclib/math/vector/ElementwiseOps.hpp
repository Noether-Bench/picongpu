
#pragma once

#include "acclib/math/math.hpp"
#include "acclib/math/vector/Vector.hpp"

#include <alpaka/alpaka.hpp>

#include <utility>

namespace acclib::math
{
    template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage, typename T_ElementFn>
    constexpr auto transform(Vector<T_Item, T_spaceDim, T_DataStorage> const& vec, T_ElementFn&& fn)
    {
        using ResultType = decltype(fn(std::declval<T_Item>()));
        Vector<ResultType, T_spaceDim> result{};
        for(uint32_t i = 0u; i < T_spaceDim; ++i)
            result[i] = fn(vec[i]);
        return result;
    }

    template<
        typename T_LeftOperandType,
        typename T_OperandType,
        uint32_t T_spaceDim,
        typename T_LeftStorage,
        typename T_RightStorage,
        typename T_ElementFn>
    constexpr auto transform(
        Vector<T_LeftOperandType, T_spaceDim, T_LeftStorage> const& a,
        Vector<T_OperandType, T_spaceDim, T_RightStorage> const& b,
        T_ElementFn&& fn)
    {
        using ResultType = decltype(fn(std::declval<T_LeftOperandType>(), std::declval<T_OperandType>()));
        Vector<ResultType, T_spaceDim> result{};
        for(uint32_t i = 0u; i < T_spaceDim; ++i)
            result[i] = fn(a[i], b[i]);
        return result;
    }

#define ACCLIB_VECTOR_UNARY_MATH_FN(functionName)                                                                      \
    template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>                                                     \
    constexpr auto functionName(Vector<T_Item, T_spaceDim, T_DataStorage> const& vec)                                          \
    {                                                                                                                 \
        return transform(vec, [](auto x) { return functionName(x); });                                                \
    }

    ACCLIB_VECTOR_UNARY_MATH_FN(log)
    ACCLIB_VECTOR_UNARY_MATH_FN(log2)
    ACCLIB_VECTOR_UNARY_MATH_FN(log10)

    ACCLIB_VECTOR_UNARY_MATH_FN(exp)

    ACCLIB_VECTOR_UNARY_MATH_FN(sqrt)
    ACCLIB_VECTOR_UNARY_MATH_FN(rsqrt)
    ACCLIB_VECTOR_UNARY_MATH_FN(cbrt)

    ACCLIB_VECTOR_UNARY_MATH_FN(abs)

    ACCLIB_VECTOR_UNARY_MATH_FN(sin)
    ACCLIB_VECTOR_UNARY_MATH_FN(cos)
    ACCLIB_VECTOR_UNARY_MATH_FN(tan)
    ACCLIB_VECTOR_UNARY_MATH_FN(asin)
    ACCLIB_VECTOR_UNARY_MATH_FN(acos)
    ACCLIB_VECTOR_UNARY_MATH_FN(atan)
    ACCLIB_VECTOR_UNARY_MATH_FN(sinh)
    ACCLIB_VECTOR_UNARY_MATH_FN(cosh)
    ACCLIB_VECTOR_UNARY_MATH_FN(tanh)
    ACCLIB_VECTOR_UNARY_MATH_FN(asinh)
    ACCLIB_VECTOR_UNARY_MATH_FN(acosh)
    ACCLIB_VECTOR_UNARY_MATH_FN(atanh)

    ACCLIB_VECTOR_UNARY_MATH_FN(ceil)
    ACCLIB_VECTOR_UNARY_MATH_FN(floor)
    ACCLIB_VECTOR_UNARY_MATH_FN(trunc)
    ACCLIB_VECTOR_UNARY_MATH_FN(round)
    ACCLIB_VECTOR_UNARY_MATH_FN(lround)
    ACCLIB_VECTOR_UNARY_MATH_FN(llround)

    ACCLIB_VECTOR_UNARY_MATH_FN(erf)

#undef ACCLIB_VECTOR_UNARY_MATH_FN

#define ACCLIB_VECTOR_BINARY_MATH_FN(functionName)                                                                     \
    template<typename T_Item, uint32_t T_spaceDim, typename T_LeftStorage, typename T_RightStorage>                               \
    constexpr auto functionName(                                                                                      \
        Vector<T_Item, T_spaceDim, T_LeftStorage> const& a,                                                                   \
        Vector<T_Item, T_spaceDim, T_RightStorage> const& b)                                                                   \
    {                                                                                                                 \
        return transform(a, b, [](auto x, auto y) { return functionName(x, y); });                                    \
    }

    ACCLIB_VECTOR_BINARY_MATH_FN(atan2)

    ACCLIB_VECTOR_BINARY_MATH_FN(min)
    ACCLIB_VECTOR_BINARY_MATH_FN(max)

    ACCLIB_VECTOR_BINARY_MATH_FN(fmod)
    ACCLIB_VECTOR_BINARY_MATH_FN(remainder)

#undef ACCLIB_VECTOR_BINARY_MATH_FN

#define ACCLIB_VECTOR_BINARY_SCALAR_MATH_FN(functionName)                                                              \
    template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage, typename T_ScalarValue>                                  \
    constexpr auto functionName(Vector<T_Item, T_spaceDim, T_DataStorage> const& vec, T_ScalarValue const scalar)                   \
    {                                                                                                                 \
        return transform(vec, [scalar](auto x) { return functionName(x, scalar); });                                  \
    }

    ACCLIB_VECTOR_BINARY_SCALAR_MATH_FN(pow)

#undef ACCLIB_VECTOR_BINARY_SCALAR_MATH_FN

}
