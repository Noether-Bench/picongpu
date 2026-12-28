

#pragma once

#include "acclib/backendHelper/acc.hpp"
#include "acclib/dimensions/Definition.hpp"

#include <alpaka/alpaka.hpp>

#include <type_traits>

namespace acclib::math
{
    namespace detail
    {
        template<typename T_AccOrBackend>
        struct MathBackendOf
        {
            using type = alpaka::math::MathStdLib;
        };

#if ALPAKA_ACC_GPU_CUDA_ENABLED
        template<typename T_DimensionCount, typename T_Idx>
        struct MathBackendOf<alpaka::AccGpuCudaRt<T_DimensionCount, T_Idx>>
        {
            using type = alpaka::math::MathUniformCudaHipBuiltIn;
        };
#endif

#if ALPAKA_ACC_GPU_HIP_ENABLED
        template<typename T_DimensionCount, typename T_Idx>
        struct MathBackendOf<alpaka::AccGpuHipRt<T_DimensionCount, T_Idx>>
        {
            using type = alpaka::math::MathUniformCudaHipBuiltIn;
        };
#endif

        ALPAKA_NO_HOST_ACC_WARNING
        template<typename T_AccOrBackend, typename T_MathInterface>
        ALPAKA_FN_HOST_ACC ALPAKA_FN_INLINE auto selectMathBackend()
        {
            using SelectedMathBackend = typename MathBackendOf<T_AccOrBackend>::type;

            using AccConceptBase = alpaka::interface::ImplementationBase<T_MathInterface, acclib::Acc<AXES1>>;

            return SelectedMathBackend{};
        }
    }

#define UNARY_MATH_WRAPPER_DETAIL(functionName, accOrBackend, mathConceptTag, mathTraitName)                  \
     \
 \
 \
                                                                                                               \
    ALPAKA_NO_HOST_ACC_WARNING                                                                                        \
    template<typename T_Item>                                                                                         \
    ALPAKA_FN_HOST_ACC ALPAKA_FN_INLINE auto functionName(                                                            \
        T_Item const& arg)  \
 \
                                                                                        \
        -> decltype(alpaka::core::declval<alpaka::math::trait::mathTraitName<                                       \
                        alpaka::interface::ImplementationBase<mathConceptTag, accOrBackend>,                      \
                        T_Item>>()(detail::selectMathBackend<accOrBackend, mathConceptTag>(), arg))                      \
    {                                                                                                                 \
        return alpaka::math::trait::mathTraitName<                                                                  \
            alpaka::interface::ImplementationBase<mathConceptTag, accOrBackend>,                                  \
            T_Item>{}(detail::selectMathBackend<accOrBackend, mathConceptTag>(), arg);                                   \
    }

#define BINARY_MATH_WRAPPER_DETAIL(functionName, accOrBackend, mathConceptTag, mathTraitName)                 \
     \
 \
 \
 \
                                                                                                               \
    ALPAKA_NO_HOST_ACC_WARNING                                                                                        \
    template<typename T_OperandType, typename T_OtherOperandType>                                                                      \
    ALPAKA_FN_HOST_ACC ALPAKA_FN_INLINE auto functionName(                                                            \
        T_OperandType const& arg1,                                                                                          \
        T_OtherOperandType const& arg2)  \
 \
                                                                                      \
        -> decltype(alpaka::core::declval<alpaka::math::trait::mathTraitName<                                       \
                        alpaka::interface::ImplementationBase<mathConceptTag, accOrBackend>,                      \
                        T_OperandType,                                                                                      \
                        T_OtherOperandType>>()(detail::selectMathBackend<accOrBackend, mathConceptTag>(), arg1, arg2))              \
    {                                                                                                                 \
        return alpaka::math::trait::mathTraitName<                                                                  \
            alpaka::interface::ImplementationBase<mathConceptTag, accOrBackend>,                                  \
            T_OperandType,                                                                                                  \
            T_OtherOperandType>{}(detail::selectMathBackend<accOrBackend, mathConceptTag>(), arg1, arg2);                           \
    }

#if ACCLIB_DEVICE_COMPILE == 0
#    define UNARY_MATH_WRAPPER(functionName, mathConceptTag, mathTraitName)                                    \
        UNARY_MATH_WRAPPER_DETAIL(functionName, alpaka::math::MathStdLib, mathConceptTag, mathTraitName)
#    define BINARY_MATH_WRAPPER(functionName, mathConceptTag, mathTraitName)                                   \
        BINARY_MATH_WRAPPER_DETAIL(functionName, alpaka::math::MathStdLib, mathConceptTag, mathTraitName)
#else
#    define UNARY_MATH_WRAPPER(functionName, mathConceptTag, mathTraitName)                                    \
        UNARY_MATH_WRAPPER_DETAIL(functionName, Acc<AXES1>, mathConceptTag, mathTraitName)
#    define BINARY_MATH_WRAPPER(functionName, mathConceptTag, mathTraitName)                                   \
        BINARY_MATH_WRAPPER_DETAIL(functionName, Acc<AXES1>, mathConceptTag, mathTraitName)
#endif

}
