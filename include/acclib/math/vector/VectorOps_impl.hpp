

#pragma once


#include "acclib/algorithms/TypePromotion.hpp"
#include "acclib/algorithms/TypeConvert.hpp"
#include "acclib/algorithms/math.hpp"
#include "acclib/math/Vector.hpp"
#include "acclib/mpi/MpiStructDescriptor.hpp"
#include "acclib/traits/ComponentElementType.hpp"
#include "acclib/traits/ComponentCountTrait.hpp"

#include <utility>

#include "acclib/math/vector/compile-time/Vector.hpp"

namespace acclib
{
    namespace traits
    {
        template<typename T_PayloadType, uint32_t T_spaceDim, typename T_DataStorage>
        struct ComponentElementType<acclib::math::Vector<T_PayloadType, T_spaceDim, T_DataStorage>, false>
        {
            using type = typename acclib::math::Vector<T_PayloadType, T_spaceDim, T_DataStorage>::type;
        };

        template<typename T_PayloadType, uint32_t T_spaceDim, typename T_DataStorage>
        struct ComponentCountTrait<acclib::math::Vector<T_PayloadType, T_spaceDim, T_DataStorage>, false>
        {
            static constexpr uint32_t value = (uint32_t) acclib::math::Vector<T_PayloadType, T_spaceDim, T_DataStorage>::dim;
        };
    }
}

namespace acclib
{
    namespace math
    {
        template<typename Type, typename T_BackingLeft, typename T_BackingRight>
        struct Cross<
            ::acclib::math::Vector<Type, AXES3, T_BackingLeft>,
            ::acclib::math::Vector<Type, AXES3, T_BackingRight>>
        {
            using storedType = ::acclib::math::Vector<Type, AXES3>;
            using result = storedType;

            HOST_DEVICE_INLINE storedType operator()(storedType const& lhs, storedType const& rhs)
            {
                return storedType(
                    lhs.y() * rhs.z() - lhs.z() * rhs.y(),
                    lhs.z() * rhs.x() - lhs.x() * rhs.z(),
                    lhs.x() * rhs.y() - lhs.y() * rhs.x());
            }
        };

        template<typename Type, uint32_t dim, typename T_BackingLeft, typename T_BackingRight>
        struct Dot<::acclib::math::Vector<Type, dim, T_BackingLeft>, ::acclib::math::Vector<Type, dim, T_BackingRight>>
        {
            using storedType = ::acclib::math::Vector<Type, dim>;
            using result = Type;

            HOST_DEVICE_INLINE result operator()(storedType const& a, storedType const& b)
            {
                ACCLIB_CASSERT(dim > 0);
                result tmp = a.x() * b.x();
                for(uint32_t i = 1; i < dim; i++)
                    tmp += a[i] * b[i];
                return tmp;
            }
        };

        template<typename Type, uint32_t dim, typename T_DataStorage>
        struct EuclidNormSq<::acclib::math::Vector<Type, dim, T_DataStorage>>
        {
            using result = typename ::acclib::math::Vector<Type, dim>::type;

            HOST_DEVICE_INLINE result operator()(::acclib::math::Vector<Type, dim, T_DataStorage> const& vector)
            {
                result tmp = acclib::math::norm(vector.x());
                for(uint32_t i = 1; i < dim; ++i)
                    tmp += acclib::math::norm(vector[i]);
                return tmp;
            }
        };

        template<typename Type, uint32_t dim, typename T_DataStorage>
        struct EuclidNorm<::acclib::math::Vector<Type, dim, T_DataStorage>>
        {
            using result = typename ::acclib::math::Vector<Type, dim>::type;

            HOST_DEVICE_INLINE result operator()(::acclib::math::Vector<Type, dim> const& vector)
            {
                result tmp = acclib::math::euclideanNormSq(vector);
                return acclib::math::sqrt(tmp);
            }
        };

        template<typename T_PositionVector, uint32_t T_axisIdx>
        HOST_DEVICE_INLINE T_PositionVector unitVectorAlong()
        {
            using Result = typename CT::make_UnitVector<T_PositionVector::dim, T_axisIdx, typename T_PositionVector::type>::type;
            return Result::toRuntimeVector();
        }

    }
}

namespace alpaka
{
    namespace math
    {
        namespace trait
        {
            template<
                typename T_Lane,
                typename T_ElementType1,
                typename T_ElementType2,
                uint32_t T_spaceDim,
                typename T_RightStorage,
                typename T_Backing2>
            struct Min<
                T_Lane,
                ::acclib::math::Vector<T_ElementType1, T_spaceDim, T_RightStorage>,
                ::acclib::math::Vector<T_ElementType2, T_spaceDim, T_Backing2>,
                void>
            {
                using ElementwiseResultType = std::decay_t<decltype(alpaka::math::min(
                    std::declval<T_Lane>(),
                    std::declval<T_ElementType1>(),
                    std::declval<T_ElementType2>()))>;
                using ResultType = ::acclib::math::Vector<ElementwiseResultType, T_spaceDim>;

                ALPAKA_FN_HOST_ACC auto operator()(
                    T_Lane const& mathBackend,
                    ::acclib::math::Vector<T_ElementType1, T_spaceDim, T_RightStorage> const& vector1,
                    ::acclib::math::Vector<T_ElementType1, T_spaceDim, T_Backing2> const& vector2) -> ResultType
                {
                    ACCLIB_CASSERT(T_spaceDim > 0);
                    ResultType tmp;
                    for(uint32_t i = 0; i < T_spaceDim; ++i)
                        tmp[i] = alpaka::math::min(mathBackend, vector1[i], vector2[i]);
                    return tmp;
                }
            };

            template<
                typename T_Lane,
                typename T_ElementType1,
                typename T_ElementType2,
                uint32_t T_spaceDim,
                typename T_RightStorage,
                typename T_Backing2>
            struct Max<
                T_Lane,
                ::acclib::math::Vector<T_ElementType1, T_spaceDim, T_RightStorage>,
                ::acclib::math::Vector<T_ElementType2, T_spaceDim, T_Backing2>,
                void>
            {
                using ElementwiseResultType = std::decay_t<decltype(alpaka::math::max(
                    std::declval<T_Lane>(),
                    std::declval<T_ElementType1>(),
                    std::declval<T_ElementType2>()))>;
                using ResultType = ::acclib::math::Vector<ElementwiseResultType, T_spaceDim>;

                ALPAKA_FN_HOST_ACC auto operator()(
                    T_Lane const& mathBackend,
                    ::acclib::math::Vector<T_ElementType1, T_spaceDim, T_RightStorage> const& vector1,
                    ::acclib::math::Vector<T_ElementType1, T_spaceDim, T_Backing2> const& vector2) -> ResultType
                {
                    ACCLIB_CASSERT(T_spaceDim > 0);
                    ResultType tmp;
                    for(uint32_t i = 0; i < T_spaceDim; ++i)
                        tmp[i] = alpaka::math::max(mathBackend, vector1[i], vector2[i]);
                    return tmp;
                }
            };
        }
    }

    namespace trait
    {
        template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>
        struct DimType<acclib::math::Vector<T_Item, T_spaceDim, T_DataStorage>>
        {
            using type = ::alpaka::DimInt<T_spaceDim>;
        };

        template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>
        struct ElemType<acclib::math::Vector<T_Item, T_spaceDim, T_DataStorage>>
        {
            using type = T_Item;
        };

        template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>
        struct GetExtents<acclib::math::Vector<T_Item, T_spaceDim, T_DataStorage>, std::enable_if_t<std::is_integral_v<T_Item>>>
        {
            using IndexVector = acclib::math::Vector<T_Item, T_spaceDim, T_DataStorage>;
            using ReversedVec = Vec<::alpaka::DimInt<T_spaceDim>, T_Item>;

            ALPAKA_FN_HOST_ACC
            constexpr auto operator()(IndexVector const& extents) -> ReversedVec
            {
                ReversedVec result;
                for(uint32_t i = 0u; i < T_spaceDim; i++)
                    result[T_spaceDim - 1 - i] = extents[i];
                return result;
            }
        };

        template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>
        struct GetOffsets<acclib::math::Vector<T_Item, T_spaceDim, T_DataStorage>, std::enable_if_t<std::is_integral_v<T_Item>>>
        {
            using IndexVector = acclib::math::Vector<T_Item, T_spaceDim, T_DataStorage>;
            using ReversedVec = Vec<::alpaka::DimInt<T_spaceDim>, T_Item>;

            ALPAKA_FN_HOST_ACC
            constexpr auto operator()(IndexVector const& offsets) -> ReversedVec
            {
                ReversedVec result;
                for(uint32_t i = 0u; i < T_spaceDim; i++)
                    result[T_spaceDim - 1 - i] = offsets[i];
                return result;
            }
        };

        template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>
        struct IdxType<acclib::math::Vector<T_Item, T_spaceDim, T_DataStorage>, std::enable_if_t<std::is_integral_v<T_Item>>>
        {
            using type = T_Item;
        };

    }

}

namespace acclib
{
    namespace algorithms
    {
        namespace precisionConvert
        {
            template<typename ConvertedType, uint32_t dim, typename T_DataStorage>
            struct TypeConvert<ConvertedType, ::acclib::math::Vector<ConvertedType, dim, T_DataStorage>>
            {
                using result = ::acclib::math::Vector<ConvertedType, dim, T_DataStorage>;
                using InputValueType = ::acclib::math::Vector<ConvertedType, dim, T_DataStorage>;

                constexpr result operator()(InputValueType const& vector) const
                {
                    return vector;
                }
            };

            template<typename ConvertedType, typename SourceElemType, uint32_t dim, typename T_DataStorage>
            struct TypeConvert<ConvertedType, ::acclib::math::Vector<SourceElemType, dim, T_DataStorage>>
            {
                using result = ::acclib::math::Vector<ConvertedType, dim>;
                using InputValueType = ::acclib::math::Vector<SourceElemType, dim, T_DataStorage>;

                constexpr result operator()(InputValueType const& vector) const
                {
                    return result(vector);
                }
            };

        }
    }
}

namespace acclib
{
    namespace algorithms
    {
        namespace promotedType
        {
            template<typename WidenedType, typename SourceElemType, uint32_t dim, typename T_DataStorage>
            struct promotedType<WidenedType, ::acclib::math::Vector<SourceElemType, dim, T_DataStorage>>
            {
                using PromotedElem = typename promotedType<SourceElemType, WidenedType>::type;
                using type = ::acclib::math::Vector<PromotedElem, dim>;
            };

        }
    }
}

namespace acclib
{
    namespace mpi
    {
        namespace def
        {
            template<uint32_t T_spaceDim>
            struct MpiStructDescriptor<::acclib::math::Vector<float, T_spaceDim>>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_FLOAT, T_spaceDim};
                }
            };

            template<uint32_t T_spaceDim, int T_N>
            struct MpiStructDescriptor<::acclib::math::Vector<float, T_spaceDim>[T_N]>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_FLOAT, T_spaceDim * T_N};
                }
            };

            template<uint32_t T_spaceDim>
            struct MpiStructDescriptor<::acclib::math::Vector<double, T_spaceDim>>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_DOUBLE, T_spaceDim};
                }
            };

            template<uint32_t T_spaceDim, int T_N>
            struct MpiStructDescriptor<::acclib::math::Vector<double, T_spaceDim>[T_N]>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_DOUBLE, T_spaceDim * T_N};
                }
            };

        }
    }
}
