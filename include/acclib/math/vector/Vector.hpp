
#pragma once

#include "acclib/algorithms/math.hpp"
#include "acclib/math/operation/Additive.hpp"
#include "acclib/math/operation/Mul.hpp"
#include "acclib/math/vector/FixedSizeStorage.hpp"
#include "acclib/static_assert.hpp"
#include "acclib/types.hpp"

#include <boost/call_traits.hpp>

#include <array>
#include <iostream>
#include <type_traits>

namespace acclib
{
    namespace math
    {
        template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage = FixedSizeStorage<T_Item, T_spaceDim>>
        struct Vector;

        template<typename Type>
        struct Vector<Type, 0>
        {
            using type = Type;
            static constexpr uint32_t dim = 0;

            template<typename RebindType>
            constexpr operator Vector<RebindType, 0>() const
            {
                return Vector<RebindType, 0>();
            }

            constexpr bool operator==(Vector const& rhs) const
            {
                return true;
            }

            constexpr bool operator!=(Vector const& rhs) const
            {
                return false;
            }

            static constexpr Vector create(Type)
            {
                ACCLIB_CASSERT_MSG(zeroDimCreateDisallowed, sizeof(Type) != 0 && false);
            }
        };

        template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>
        struct Vector : private T_DataStorage
        {
            using Storage = T_DataStorage;
            using type = T_Item;
            static constexpr uint32_t dim = T_spaceDim;

            ACCLIB_CASSERT_MSG(zeroDimVectorDisallowed, dim > 0u);

            static constexpr uint32_t size()
            {
                return dim;
            }

            constexpr Vector() = default;

            template<
                typename F,
                std::enable_if_t<std::is_invocable_v<F, std::integral_constant<uint32_t, 0u>>, uint32_t> = 0u>
            constexpr explicit Vector(F&& generator)
                : Vector(std::forward<F>(generator), std::make_integer_sequence<uint32_t, dim>{})
            {
            }

        private:
            template<typename F, uint32_t... Is>
            constexpr explicit Vector(F&& generator, std::integer_sequence<uint32_t, Is...>)
                : Storage{generator(std::integral_constant<uint32_t, Is>{})...}
            {
            }

        public:
            template<typename... T_Args>
            requires(sizeof...(T_Args) == T_spaceDim) && (std::is_convertible_v<T_Args, T_Item> && ...)
            constexpr Vector(T_Args... args) : Storage(static_cast<T_Item>(args)...)
            {
            }

            constexpr Vector(Storage const& storage) : Storage(storage)
            {
            }

            constexpr Vector(Vector const& other) = default;

            template<typename T_OperandStorage>
            constexpr Vector(Vector<T_Item, T_spaceDim, T_OperandStorage> const& other)
                : Vector([&](uint32_t const i) constexpr { return other[i]; })
            {
            }

            template<
                typename T_SourceType,
                typename T_OperandStorage,
                typename = std::enable_if_t<std::is_convertible_v<T_SourceType, T_Item>>>
            constexpr explicit Vector(Vector<T_SourceType, dim, T_OperandStorage> const& other)
                : Vector([&](uint32_t const i) constexpr { return static_cast<T_Item>(other[i]); })
            {
            }

            template<typename T_CoordType>
            constexpr explicit Vector(alpaka::Vec<::alpaka::DimInt<T_spaceDim>, T_CoordType> const& alpakaVec)
                : Vector([&](uint32_t const i) constexpr { return alpakaVec[T_spaceDim - 1 - i]; })
            {
            }

            template<uint32_t T_sfinaeDim = T_spaceDim, typename = typename std::enable_if<T_sfinaeDim == 1u>::type>
            constexpr explicit operator type()
            {
                return (*this)[0];
            }

            static constexpr Vector create(T_Item const& value)
            {
                Vector result([=](uint32_t const) { return value; });

                return result;
            }

            constexpr Vector toRuntimeVector() const
            {
                return *this;
            }

            constexpr Vector revert() const
            {
                Vector reversedVector{};
                for(uint32_t i = 0u; i < dim; i++)
                    reversedVector[dim - 1 - i] = (*this)[i];

                return reversedVector;
            }

            constexpr Vector& operator=(Vector const&) = default;

            constexpr Vector operator-() const
            {
                return Vector([this](uint32_t const i) constexpr { return -(*this)[i]; });
            }

#define ACCLIB_VECTOR_ASSIGN_OP(op)                                                                                    \
    template<typename T_OperandStorage>                                                                                 \
    constexpr Vector& operator op(Vector<T_Item, T_spaceDim, T_OperandStorage> const& rhs)                                   \
    {                                                                                                                 \
        for(uint32_t i = 0u; i < dim; i++)                                                                            \
            (*this)[i] op rhs[i];                                                                                     \
        return *this;                                                                                                 \
    }                                                                                                                 \
    constexpr Vector& operator op(T_Item const value)                                                                 \
    {                                                                                                                 \
        for(uint32_t i = 0u; i < dim; i++)                                                                            \
            (*this)[i] op value;                                                                                      \
        return *this;                                                                                                 \
    }
            ACCLIB_VECTOR_ASSIGN_OP(+=)
            ACCLIB_VECTOR_ASSIGN_OP(-=)
            ACCLIB_VECTOR_ASSIGN_OP(/=)
            ACCLIB_VECTOR_ASSIGN_OP(*=)
            ACCLIB_VECTOR_ASSIGN_OP(=)

#undef ACCLIB_VECTOR_ASSIGN_OP


            constexpr type& operator[](uint32_t const idx)
            {
                return Storage::operator[](idx);
            }

            constexpr type const& operator[](uint32_t const idx) const
            {
                return Storage::operator[](idx);
            }

#define ACCLIB_NAMED_ARRAY_ACCESS(functionName, componentIdx)                                                              \
    template<uint32_t T_sfinaeDim = dim, std::enable_if_t<T_sfinaeDim >= componentIdx + 1u, int> = 0>                       \
    constexpr type& functionName()                                                                                    \
    {                                                                                                                 \
        return (*this)[componentIdx];                                                                                     \
    }                                                                                                                 \
    template<uint32_t T_sfinaeDim = dim, std::enable_if_t<T_sfinaeDim >= componentIdx + 1u, int> = 0>                       \
    constexpr type const& functionName() const                                                                        \
    {                                                                                                                 \
        return (*this)[componentIdx];                                                                                     \
    }

            ACCLIB_NAMED_ARRAY_ACCESS(x, 0)
            ACCLIB_NAMED_ARRAY_ACCESS(y, 1)
            ACCLIB_NAMED_ARRAY_ACCESS(z, 2)
            ACCLIB_NAMED_ARRAY_ACCESS(w, 3)

#undef ACCLIB_NAMED_ARRAY_ACCESS


            template<uint32_t T_subDim>
            constexpr Vector<T_Item, T_subDim> shrink() const
            {
                ACCLIB_CASSERT_MSG(
                    plainShrinkSubDimLimit,
                    T_subDim <= dim);
                Vector<T_Item, T_subDim> result{};
                for(uint32_t i = 0u; i < T_subDim; i++)
                    result[i] = (*this)[i];

                return result;
            }

            template<uint32_t T_subDim>
            HOST_DEVICE_INLINE Vector<type, T_subDim> shrink(int const startIdx) const
            {
                ACCLIB_CASSERT_MSG(
                    offsetShrinkSubDimLimit,
                    T_subDim <= dim);
                Vector<type, T_subDim> result;
                for(uint32_t i = 0u; i < T_subDim; i++)
                    result[i] = (*this)[(startIdx + i) % dim];
                return result;
            }

            template<uint32_t dimToDrop, uint32_t T_sfinaeDim = T_spaceDim, std::enable_if_t<T_sfinaeDim >= 2u, int> = 0>
            constexpr Vector<type, dim - 1> remove() const
            {
                Vector<type, dim - 1> result{};
                for(uint32_t i = 0u; i < dim - 1; ++i)
                {
                    int const originalAxis = i >= dimToDrop ? i + 1 : i;
                    result[i] = (*this)[originalAxis];
                }
                return result;
            }

            template<typename T_ReduceResult, typename T_ReduceOp>
            constexpr T_ReduceResult reduce(T_ReduceResult init, T_ReduceOp op) const
            {
                T_ReduceResult result = init;
                for(uint32_t i = 0u; i < dim; i++)
                    op(result, (*this)[i]);
                return result;
            }

            constexpr type componentProduct() const
            {
                return reduce(type(1), operation::Mul{});
            }

            constexpr type componentSum() const
            {
                return reduce(type(0), operation::Add{});
            }

            template<typename T_OperandStorage>
            constexpr bool operator==(Vector<T_Item, T_spaceDim, T_OperandStorage> const& rhs) const
            {
                bool result = true;
                for(uint32_t i = 0u; i < dim; i++)
                    result = result && ((*this)[i] == rhs[i]);
                return result;
            }

            template<typename T_OperandStorage>
            constexpr bool operator!=(Vector<T_Item, T_spaceDim, T_OperandStorage> const& rhs) const
            {
                return !((*this) == rhs);
            }

            std::string toString(std::string const separator = ",", std::string const bracketChars = "{}") const
            {
                std::string opening_bracket;
                std::string closing_bracket;
                size_t enclosure_count = bracketChars.size();

                if(enclosure_count > 0)
                {
                    opening_bracket = bracketChars[0 % enclosure_count];
                    closing_bracket = bracketChars[1 % enclosure_count];
                }

                std::stringstream stream;
                stream << opening_bracket << (*this)[0];

                for(uint32_t i = 1u; i < dim; ++i)
                    stream << separator << (*this)[i];
                stream << closing_bracket;
                return stream.str();
            }

            HOST_DEVICE_INLINE alpaka::Vec<::alpaka::DimInt<T_spaceDim>, BufferIndexType> toMemoryIndexVec() const
            {
                static_assert(std::is_integral_v<T_Item>);
                alpaka::Vec<::alpaka::DimInt<T_spaceDim>, BufferIndexType> result;
                for(uint32_t i = 0u; i < T_spaceDim; i++)
                    result[T_spaceDim - 1 - i] = static_cast<BufferIndexType>((*this)[i]);
                return result;
            }

            HOST_DEVICE_INLINE alpaka::Vec<::alpaka::DimInt<T_spaceDim>, IdxType> toKernelIndexVec() const
            {
                static_assert(std::is_integral_v<T_Item>);
                alpaka::Vec<::alpaka::DimInt<T_spaceDim>, IdxType> result;
                for(uint32_t i = 0u; i < T_spaceDim; i++)
                    result[T_spaceDim - 1 - i] = static_cast<IdxType>((*this)[i]);
                return result;
            }
        };

        template<std::size_t I, typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>
        constexpr auto get(Vector<T_Item, T_spaceDim, T_DataStorage> const& v)
        {
            return v[I];
        }

        template<std::size_t I, typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>
        constexpr auto& get(Vector<T_Item, T_spaceDim, T_DataStorage>& v)
        {
            return v[I];
        }

        template<typename T_1, typename... T_Args>
        ALPAKA_FN_HOST_ACC Vector(T_1, T_Args...)
            -> Vector<T_1, uint32_t(sizeof...(T_Args) + 1u), FixedSizeStorage<T_1, uint32_t(sizeof...(T_Args) + 1u)>>;

        template<typename Type, uint32_t dim, typename T_DataStorage>
        std::ostream& operator<<(std::ostream& s, Vector<Type, dim, T_DataStorage> const& vec)
        {
            return s << vec.toString();
        }

#define ACCLIB_VECTOR_BINARY_OP(resultElemType, op)                                                                  \
    template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage, typename T_OperandStorage>                            \
    constexpr auto operator op(                                                                                       \
        const Vector<T_Item, T_spaceDim, T_DataStorage>& lhs,                                                                  \
        const Vector<T_Item, T_spaceDim, T_OperandStorage>& rhs)                                                             \
    {                                                                                                                 \
         \
 \
                                                                                                           \
        Vector<resultElemType, T_spaceDim> result{};                                                                     \
        for(uint32_t i = 0u; i < T_spaceDim; i++)                                                                          \
            result[i] = lhs[i] op rhs[i];                                                                             \
        return result;                                                                                                \
    }                                                                                                                 \
                                                                                                                      \
    template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>                                                     \
    constexpr auto operator op(                                                                                       \
        const Vector<T_Item, T_spaceDim, T_DataStorage>& lhs,                                                                  \
        typename Vector<T_Item, T_spaceDim, T_DataStorage>::type rhs)                                                          \
    {                                                                                                                 \
         \
 \
                                                                                                           \
        Vector<resultElemType, T_spaceDim> result{};                                                                     \
        for(uint32_t i = 0u; i < T_spaceDim; i++)                                                                          \
            result[i] = lhs[i] op rhs;                                                                                \
        return result;                                                                                                \
    }                                                                                                                 \
    template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>                                                     \
    constexpr auto operator op(                                                                                       \
        typename Vector<T_Item, T_spaceDim, T_DataStorage>::type lhs,                                                          \
        const Vector<T_Item, T_spaceDim, T_DataStorage>& rhs)                                                                  \
    {                                                                                                                 \
         \
 \
                                                                                                           \
        Vector<resultElemType, T_spaceDim> result{};                                                                     \
        for(uint32_t i = 0u; i < T_spaceDim; i++)                                                                          \
            result[i] = lhs op rhs[i];                                                                                \
        return result;                                                                                                \
    }
        ACCLIB_VECTOR_BINARY_OP(T_Item, +)
        ACCLIB_VECTOR_BINARY_OP(T_Item, -)
        ACCLIB_VECTOR_BINARY_OP(T_Item, *)
        ACCLIB_VECTOR_BINARY_OP(T_Item, /)
        ACCLIB_VECTOR_BINARY_OP(bool, >=)
        ACCLIB_VECTOR_BINARY_OP(bool, >)
        ACCLIB_VECTOR_BINARY_OP(bool, <=)
        ACCLIB_VECTOR_BINARY_OP(bool, <)
        ACCLIB_VECTOR_BINARY_OP(T_Item, %)

#undef ACCLIB_VECTOR_BINARY_OP



        template<
            typename T_IndexScalar,
            typename T_DataStorage,
            typename T_OperandStorage,
            uint32_t T_spaceDim,
            typename = std::enable_if_t<std::is_integral_v<T_IndexScalar> && T_spaceDim >= AXES2>>
        constexpr T_IndexScalar linearize(
            Vector<T_IndexScalar, T_spaceDim - 1u, T_DataStorage> const& size,
            Vector<T_IndexScalar, T_spaceDim, T_OperandStorage> const& idx)
        {
            T_IndexScalar linearIdx{idx[T_spaceDim - 1u]};
            for(int d = T_spaceDim - 2; d >= 0; --d)
                linearIdx = linearIdx * size[d] + idx[d];

            return linearIdx;
        }

        template<
            typename T_IndexScalar,
            typename T_DataStorage,
            typename T_OperandStorage,
            uint32_t T_spaceDim,
            typename = std::enable_if_t<std::is_integral_v<T_IndexScalar>>>
        constexpr T_IndexScalar linearize(
            Vector<T_IndexScalar, T_spaceDim, T_DataStorage> const& size,
            Vector<T_IndexScalar, T_spaceDim, T_OperandStorage> const& idx)
        {
            return linearize(size.template shrink<T_spaceDim - 1u>(), idx);
        }

        template<
            typename T_IndexScalar,
            typename T_DataStorage,
            typename T_OperandStorage,
            typename = std::enable_if_t<std::is_integral_v<T_IndexScalar>>>
        HOST_DEVICE_INLINE T_IndexScalar linearize(
            Vector<T_IndexScalar, AXES1, T_DataStorage> const&,
            Vector<T_IndexScalar, AXES1, T_OperandStorage> const& idx)
        {
            return idx.x();
        }


        template<
            typename T_IndexScalar,
            typename T_DataStorage,
            uint32_t T_spaceDim,
            typename = std::enable_if_t<std::is_integral_v<T_IndexScalar> && T_spaceDim >= AXES2>>
        HOST_DEVICE_INLINE auto linearToNdCoords(Vector<T_IndexScalar, T_spaceDim, T_DataStorage> const& size, T_IndexScalar linearIdx)
        {
            Vector<T_IndexScalar, T_spaceDim - 1u> cumulativeExtents;
            cumulativeExtents[0] = size[0];
            for(uint32_t d = 1u; d < T_spaceDim - 1u; ++d)
                cumulativeExtents[d] = size[d] * cumulativeExtents[d - 1u];

            Vector<T_IndexScalar, T_spaceDim> result;
            for(uint32_t d = T_spaceDim - 1u; d >= 1u; --d)
            {
                result[d] = linearIdx / cumulativeExtents[d - 1];
                linearIdx -= cumulativeExtents[d - 1] * result[d];
            }
            result[0] = linearIdx;
            return result;
        }

        template<
            typename T_IndexScalar,
            typename T_DataStorage,
            typename = std::enable_if_t<std::is_integral_v<T_IndexScalar>>>
        HOST_DEVICE_INLINE auto linearToNdCoords(Vector<T_IndexScalar, AXES1, T_DataStorage> const& size, T_IndexScalar linearIdx)
        {
            return linearIdx;
        }


        template<typename T_PositionVector, uint32_t T_axisIdx>
        HOST_DEVICE_INLINE T_PositionVector unitVectorAlong();

    }
}

namespace std
{
    template<typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>
    struct tuple_size<acclib::math::Vector<T_Item, T_spaceDim, T_DataStorage>>
    {
        static constexpr std::size_t value = T_spaceDim;
    };

    template<std::size_t I, typename T_Item, uint32_t T_spaceDim, typename T_DataStorage>
    struct tuple_element<I, acclib::math::Vector<T_Item, T_spaceDim, T_DataStorage>>
    {
        using type = T_Item;
    };
}
