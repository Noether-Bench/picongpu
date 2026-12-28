
#pragma once

#include "acclib/math/vector/Vector.hpp"
#include "acclib/types.hpp"

#include <boost/mpl/aux_/na.hpp>

#include <cstdint>

namespace acclib
{
    namespace math
    {
        namespace CT
        {
            namespace detail
            {
                struct na
                {
                };

                template<typename Elem0>
                struct ElemTypeOf
                {
                    using type = Elem0;
                };

                template<typename T, T value>
                struct ElemTypeOf<std::integral_constant<T, value>>
                {
                    using type = T;
                };

                template<>
                struct ElemTypeOf<detail::na>
                {
                    using type = mp_int<0u>;
                };

            }

            template<typename Elem0 = detail::na, typename Arg1 = detail::na, typename Arg2 = detail::na>
            struct Vector
            {
                using x = Elem0;
                using y = Arg1;
                using z = Arg2;

                using metaList = mp_remove<mp_list<x, y, z>, detail::na>;

                template<uint32_t element>
                struct at
                {
                    using type = mp_at_c<metaList, element>;
                };

                static constexpr uint32_t dim = mp_size<metaList>::value;

                using type = typename detail::ElemTypeOf<x>::type;
                using This = Vector<x, y, z>;
                using Runtime_type = math::Vector<type, dim>;
                using vector_self = This;

                template<typename RebindType>
                HOST_DEVICE_INLINE operator math::Vector<RebindType, dim>() const
                {
                    return toRuntimeVector();
                }

                template<uint32_t T_sfinaeDim = dim, std::enable_if_t<T_sfinaeDim == 1u, int> = 0>
                static constexpr Runtime_type toRuntimeVector()
                {
                    return Runtime_type(This::x::value);
                }

                template<uint32_t T_sfinaeDim = dim, std::enable_if_t<T_sfinaeDim == 2u, int> = 0>
                static constexpr Runtime_type toRuntimeVector()
                {
                    return Runtime_type(This::x::value, This::y::value);
                }

                template<uint32_t T_sfinaeDim = dim, std::enable_if_t<T_sfinaeDim == 3u, int> = 0>
                static constexpr Runtime_type toRuntimeVector()
                {
                    return Runtime_type(This::x::value, This::y::value, This::z::value);
                }
            };



            template<typename Lhs, typename Rhs, template<typename...> typename T_BinaryOp>
            struct elementwiseCombine
            {
                using type =
                    typename elementwiseCombine<typename Lhs::vector_self, typename Rhs::vector_self, T_BinaryOp>::
                        type;
            };

            template<typename T_LeftType, typename T_RightType, template<typename...> typename T_BinaryOp>
            struct elementwiseCombine<CT::Vector<T_LeftType>, CT::Vector<T_RightType>, T_BinaryOp>
            {
                using OperatorOutput = T_BinaryOp<T_LeftType, T_RightType>;
                using type = CT::Vector<OperatorOutput>;
            };

            template<
                typename T_LeftType0,
                typename T_LeftType1,
                typename T_RightType0,
                typename T_RightType1,
                template<typename...> typename T_BinaryOp>
            struct elementwiseCombine<CT::Vector<T_LeftType0, T_LeftType1>, CT::Vector<T_RightType0, T_RightType1>, T_BinaryOp>
            {
                using OperatorOutput0 = T_BinaryOp<T_LeftType0, T_RightType0>;
                using OperatorOutput1 = T_BinaryOp<T_LeftType1, T_RightType1>;
                using type = CT::Vector<OperatorOutput0, OperatorOutput1>;
            };

            template<
                typename T_LeftType0,
                typename T_LeftType1,
                typename T_LeftType2,
                typename T_RightType0,
                typename T_RightType1,
                typename T_RightType2,
                template<typename...> typename T_BinaryOp>
            struct elementwiseCombine<
                CT::Vector<T_LeftType0, T_LeftType1, T_LeftType2>,
                CT::Vector<T_RightType0, T_RightType1, T_RightType2>,
                T_BinaryOp>
            {
                using OperatorOutput0 = T_BinaryOp<T_LeftType0, T_RightType0>;
                using OperatorOutput1 = T_BinaryOp<T_LeftType1, T_RightType1>;
                using OperatorOutput2 = T_BinaryOp<T_LeftType2, T_RightType2>;
                using type = CT::Vector<OperatorOutput0, OperatorOutput1, OperatorOutput2>;
            };

            template<typename A, typename B>
            using mp_multiply = std::integral_constant<decltype(A::value * B::value), A::value * B::value>;


            template<typename Lhs, typename Rhs>
            struct add
            {
                using type =
                    typename elementwiseCombine<typename Lhs::vector_self, typename Rhs::vector_self, mp_plus>::type;
            };


            template<typename Lhs, typename Rhs>
            struct mul
            {
                using type =
                    typename elementwiseCombine<typename Lhs::vector_self, typename Rhs::vector_self, mp_multiply>::type;
            };


            template<typename Lhs, typename Rhs = void>
            struct max
            {
                using type =
                    typename elementwiseCombine<typename Lhs::vector_self, typename Rhs::vector_self, mp_max>::type;
            };

            template<typename T_ArrayLike>
            struct max<T_ArrayLike, void>
            {
                using type = mp_apply<mp_max, typename T_ArrayLike::metaList>;
            };



            template<typename Lhs, typename Rhs = void>
            struct min
            {
                using type =
                    typename elementwiseCombine<typename Lhs::vector_self, typename Rhs::vector_self, mp_min>::type;
            };

            template<typename T_ArrayLike>
            struct min<T_ArrayLike, void>
            {
                using type = mp_apply<mp_min, typename T_ArrayLike::metaList>;
            };


            template<typename Lhs, typename Rhs>
            struct dot
            {
                using ProductVector = typename mul<Lhs, Rhs>::type;
                using type = mp_fold<typename ProductVector::metaList, mp_int<0>, mp_plus>;
            };


            template<typename T_ArrayLike>
            struct extentProd
            {
                using type = mp_fold<typename T_ArrayLike::metaList, mp_int<1>, mp_multiply>;
            };


            template<typename T_ArrayLike, uint32_t T_spaceDim>
            struct truncateTo;

            template<typename T_ArrayLike>
            struct truncateTo<T_ArrayLike, AXES3>
            {
                using Vec = T_ArrayLike;
                using type = CT::Vector<typename Vec::x, typename Vec::y, typename Vec::z>;
            };

            template<typename T_ArrayLike>
            struct truncateTo<T_ArrayLike, AXES2>
            {
                using Vec = T_ArrayLike;
                using type = CT::Vector<typename Vec::x, typename Vec::y>;
            };

            template<typename T_ArrayLike>
            struct truncateTo<T_ArrayLike, AXES1>
            {
                using Vec = T_ArrayLike;
                using type = CT::Vector<typename Vec::x>;
            };


            template<typename T_ArrayLike, typename T_ComponentIndex, typename T_Value>
            struct Assign;

            template<typename T_Value, typename T_0, typename T_1, typename T_2, typename T_IndexScalar>
            struct Assign<acclib::math::CT::Vector<T_0, T_1, T_2>, std::integral_constant<T_IndexScalar, 0>, T_Value>
            {
                using type = acclib::math::CT::Vector<T_Value, T_1, T_2>;
            };

            template<typename T_Value, typename T_0, typename T_1, typename T_2, typename T_IndexScalar>
            struct Assign<acclib::math::CT::Vector<T_0, T_1, T_2>, std::integral_constant<T_IndexScalar, 1>, T_Value>
            {
                using type = acclib::math::CT::Vector<T_0, T_Value, T_2>;
            };

            template<typename T_Value, typename T_0, typename T_1, typename T_2, typename T_IndexScalar>
            struct Assign<acclib::math::CT::Vector<T_0, T_1, T_2>, std::integral_constant<T_IndexScalar, 2>, T_Value>
            {
                using type = acclib::math::CT::Vector<T_0, T_1, T_Value>;
            };

            template<typename T_ArrayLike, typename T_ComponentIndex, typename T_Value>
            struct SetComponentIfInRange
            {
                using type = mp_if_c < T_ComponentIndex::
                                 value<T_ArrayLike::dim, typename Assign<T_ArrayLike, T_ComponentIndex, T_Value>::type, T_ArrayLike>;
            };


            template<typename T_ArrayLike, size_t T_position>
            struct ElemAt
            {
                using type = mp_at_c<typename T_ArrayLike::metaList, T_position>;
            };


            template<typename T_ArrayLike, typename T_Idx>
            struct At
            {
                using type = mp_at<typename T_ArrayLike::metaList, T_Idx>;
            };


            template<uint32_t T_spaceDim, typename T_Item>
            struct make_FilledVector;

            template<typename T_Item>
            struct make_FilledVector<1, T_Item>
            {
                using type = acclib::math::CT::Vector<T_Item>;
            };

            template<typename T_Item>
            struct make_FilledVector<2, T_Item>
            {
                using type = acclib::math::CT::Vector<T_Item, T_Item>;
            };

            template<typename T_Item>
            struct make_FilledVector<3, T_Item>
            {
                using type = acclib::math::CT::Vector<T_Item, T_Item, T_Item>;
            };


            template<uint32_t T_spaceDim, uint32_t T_axisIdx, typename T_Elem = int>
            struct make_UnitVector
            {
                using ZeroVector = typename make_FilledVector<T_spaceDim, std::integral_constant<T_Elem, 0u>>::type;
                using type = typename SetComponentIfInRange<
                    ZeroVector,
                    std::integral_constant<size_t, T_axisIdx>,
                    std::integral_constant<T_Elem, 1>>::type;
            };

        }
    }
}
