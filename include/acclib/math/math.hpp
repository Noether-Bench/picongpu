

#pragma once

#include "acclib/math/MathBackend.hpp"

#include <alpaka/alpaka.hpp>

namespace acclib::math
{
    UNARY_MATH_WRAPPER(abs, alpaka::math::ConceptMathAbs, Abs)

    BINARY_MATH_WRAPPER(min, alpaka::math::ConceptMathMin, Min)

    BINARY_MATH_WRAPPER(max, alpaka::math::ConceptMathMax, Max)

    UNARY_MATH_WRAPPER(erf, alpaka::math::ConceptMathErf, Erf)

    UNARY_MATH_WRAPPER(exp, alpaka::math::ConceptMathExp, Exp)

    UNARY_MATH_WRAPPER(log, alpaka::math::ConceptMathLog, Log)

    UNARY_MATH_WRAPPER(log2, alpaka::math::ConceptMathLog2, Log2)

    UNARY_MATH_WRAPPER(log10, alpaka::math::ConceptMathLog10, Log10)

    BINARY_MATH_WRAPPER(fmod, alpaka::math::ConceptMathFmod, Fmod)

    BINARY_MATH_WRAPPER(remainder, alpaka::math::ConceptMathRemainder, Remainder)

    BINARY_MATH_WRAPPER(pow, alpaka::math::ConceptMathPow, Pow)

    UNARY_MATH_WRAPPER(sqrt, alpaka::math::ConceptMathSqrt, Sqrt)

    UNARY_MATH_WRAPPER(rsqrt, alpaka::math::ConceptMathRsqrt, Rsqrt)

    UNARY_MATH_WRAPPER(cbrt, alpaka::math::ConceptMathCbrt, Cbrt)

    UNARY_MATH_WRAPPER(ceil, alpaka::math::ConceptMathCeil, Ceil)

    UNARY_MATH_WRAPPER(floor, alpaka::math::ConceptMathFloor, Floor)

    UNARY_MATH_WRAPPER(trunc, alpaka::math::ConceptMathTrunc, Trunc)

    UNARY_MATH_WRAPPER(round, alpaka::math::ConceptMathRound, Round)

    UNARY_MATH_WRAPPER(lround, alpaka::math::ConceptMathRound, Lround)

    UNARY_MATH_WRAPPER(llround, alpaka::math::ConceptMathRound, Llround)

    UNARY_MATH_WRAPPER(sin, alpaka::math::ConceptMathSin, Sin)

    UNARY_MATH_WRAPPER(cos, alpaka::math::ConceptMathCos, Cos)

    UNARY_MATH_WRAPPER(tan, alpaka::math::ConceptMathTan, Tan)

    UNARY_MATH_WRAPPER(asin, alpaka::math::ConceptMathAsin, Asin)

    UNARY_MATH_WRAPPER(acos, alpaka::math::ConceptMathAcos, Acos)

    UNARY_MATH_WRAPPER(atan, alpaka::math::ConceptMathAtan, Atan)

    BINARY_MATH_WRAPPER(atan2, alpaka::math::ConceptMathAtan2, Atan2)

    UNARY_MATH_WRAPPER(sinh, alpaka::math::ConceptMathSinh, Sinh)

    UNARY_MATH_WRAPPER(cosh, alpaka::math::ConceptMathCosh, Cosh)

    UNARY_MATH_WRAPPER(tanh, alpaka::math::ConceptMathTanh, Tanh)

    UNARY_MATH_WRAPPER(asinh, alpaka::math::ConceptMathAsin, Asinh)

    UNARY_MATH_WRAPPER(acosh, alpaka::math::ConceptMathAcosh, Acosh)

    UNARY_MATH_WRAPPER(atanh, alpaka::math::ConceptMathAtanh, Atanh)
}
